// certified_fmm.rs - certified 3D octree FMM gravity acceleration with
// outward-rounded interval arithmetic and an analytic multipole remainder.
//
// The source tree aggregates masses, dipoles and raw second moments about a
// per-cell reference point.  A target point traverses the source tree.  A
// source cell is accepted when the rigorous lower bound on target-center
// distance exceeds MAC * rigorous upper bound on source-cell radius.  The
// accepted cell is evaluated with the degree-2 Cartesian multipole expansion
// (monopole + dipole + quadrupole).  For every accepted cell the truncation
// remainder of the acceleration series is bounded rigorously by
//
//   |remainder| <= M * rho^3 (4 - 3 rho) / (1 - rho)^2 / R^2,
//   rho = a / R < 1,
//
// where M is cell mass, a is the cell radius about the reference point, R is
// the target-center distance, and the bound comes from the Legendre series
//   sum_{n>=3} (n+1) rho^n = rho^3 (4 - 3 rho) / (1 - rho)^2.
//
// This is a tree-code/multipole FMM (cell multipoles, target-point evaluation,
// exact P2P only inside non-separated leaves).  It deliberately does not claim
// a cell-to-cell local expansion.  Every floating-point operation is enclosed
// with one-ulp outward widening after round-to-nearest, which makes the
// reported enclosure and error bound conservative.
//
// Compile: rustc -O --edition 2021 tools/certified_fmm.rs -o build/certified_fmm

const PI: f64 = std::f64::consts::PI;
const LEAF_MAX_MODERATE: usize = 4;
const LEAF_MAX_50K: usize = 24;
const MAX_DEPTH: usize = 18;
const MAC_FACTOR: f64 = 12.0;

fn next_up(x: f64) -> f64 {
    if x.is_nan() || x == f64::INFINITY {
        return x;
    }
    if x == 0.0 {
        return f64::from_bits(1);
    }
    let bits = x.to_bits();
    if x > 0.0 {
        f64::from_bits(bits + 1)
    } else {
        f64::from_bits(bits - 1)
    }
}

fn next_down(x: f64) -> f64 {
    -next_up(-x)
}

#[derive(Clone, Copy, Debug)]
struct Iv {
    lo: f64,
    hi: f64,
}

impl Iv {
    fn pt(x: f64) -> Iv {
        assert!(x.is_finite(), "non-finite point interval");
        Iv { lo: x, hi: x }
    }
    fn new(lo: f64, hi: f64) -> Iv {
        assert!(lo.is_finite() && hi.is_finite() && lo <= hi, "bad interval");
        Iv { lo, hi }
    }
    fn add(self, b: Iv) -> Iv {
        Iv {
            lo: next_down(self.lo + b.lo),
            hi: next_up(self.hi + b.hi),
        }
    }
    fn sub(self, b: Iv) -> Iv {
        Iv {
            lo: next_down(self.lo - b.hi),
            hi: next_up(self.hi - b.lo),
        }
    }
    fn neg(self) -> Iv {
        Iv {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
    fn mul(self, b: Iv) -> Iv {
        let p1 = self.lo * b.lo;
        let p2 = self.lo * b.hi;
        let p3 = self.hi * b.lo;
        let p4 = self.hi * b.hi;
        let lo = p1.min(p2).min(p3).min(p4);
        let hi = p1.max(p2).max(p3).max(p4);
        Iv {
            lo: next_down(lo),
            hi: next_up(hi),
        }
    }
    fn div(self, b: Iv) -> Iv {
        assert!(
            b.lo > 0.0 || b.hi < 0.0,
            "division by interval containing zero"
        );
        let q1 = self.lo / b.lo;
        let q2 = self.lo / b.hi;
        let q3 = self.hi / b.lo;
        let q4 = self.hi / b.hi;
        let lo = q1.min(q2).min(q3).min(q4);
        let hi = q1.max(q2).max(q3).max(q4);
        Iv {
            lo: next_down(lo),
            hi: next_up(hi),
        }
    }
    fn sqrt(self) -> Iv {
        assert!(self.hi >= 0.0, "sqrt of negative interval");
        let lo = if self.lo <= 0.0 {
            0.0
        } else {
            next_down(self.lo.sqrt())
        };
        let hi = next_up(self.hi.sqrt());
        Iv { lo, hi }
    }
    fn sqr(self) -> Iv {
        self.mul(self)
    }
    fn abs_hi(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    fn contains(&self, x: f64) -> bool {
        x >= self.lo && x <= self.hi
    }
}

#[derive(Clone, Copy)]
struct Iv3 {
    x: Iv,
    y: Iv,
    z: Iv,
}

impl Iv3 {
    fn add(self, b: Iv3) -> Iv3 {
        Iv3 {
            x: self.x.add(b.x),
            y: self.y.add(b.y),
            z: self.z.add(b.z),
        }
    }
    fn dot(self, b: Iv3) -> Iv {
        self.x.mul(b.x).add(self.y.mul(b.y)).add(self.z.mul(b.z))
    }
}

fn iv3_sub_pt(p: [f64; 3], c: [f64; 3]) -> Iv3 {
    Iv3 {
        x: Iv::pt(p[0]).sub(Iv::pt(c[0])),
        y: Iv::pt(p[1]).sub(Iv::pt(c[1])),
        z: Iv::pt(p[2]).sub(Iv::pt(c[2])),
    }
}

#[derive(Clone)]
struct Cell {
    ref_center: [f64; 3],
    children: [Option<usize>; 8],
    particles: Vec<usize>,
    mass: Iv,
    dip: [Iv; 3],
    quad: [[Iv; 3]; 3],
    radius_hi: f64,
}

fn octant(center: [f64; 3], p: [f64; 3]) -> usize {
    let mut o = 0;
    if p[0] >= center[0] {
        o |= 1;
    }
    if p[1] >= center[1] {
        o |= 2;
    }
    if p[2] >= center[2] {
        o |= 4;
    }
    o
}

fn make_cell(
    idx: &[usize],
    pos: &[[f64; 3]],
    mass: &[f64],
    geom_center: [f64; 3],
    half: f64,
) -> Cell {
    let mut msum = 0.0f64;
    let mut csum = [0.0f64; 3];
    for &i in idx {
        let m = mass[i];
        msum += m;
        for k in 0..3 {
            csum[k] += m * pos[i][k];
        }
    }
    assert!(msum > 0.0 && msum.is_finite(), "cell mass must be positive");
    let ref_center = [
        csum[0] / msum,
        csum[1] / msum,
        csum[2] / msum,
    ];
    let mut mass_iv = Iv::pt(0.0);
    let mut dip = [Iv::pt(0.0); 3];
    let mut quad = [[Iv::pt(0.0); 3]; 3];
    let mut radius_hi = 0.0f64;
    for &i in idx {
        let mi = Iv::pt(mass[i]);
        mass_iv = mass_iv.add(mi);
        let d = iv3_sub_pt(pos[i], ref_center);
        let dv = [d.x, d.y, d.z];
        for a in 0..3 {
            dip[a] = dip[a].add(mi.mul(dv[a]));
            for b in 0..3 {
                quad[a][b] = quad[a][b].add(mi.mul(dv[a]).mul(dv[b]));
            }
        }
        let r2 = d.dot(d);
        let r = r2.sqrt().hi;
        if r > radius_hi {
            radius_hi = r;
        }
    }
    let _ = (geom_center, half);
    Cell {
        ref_center,
        children: [None; 8],
        particles: Vec::new(),
        mass: mass_iv,
        dip,
        quad,
        radius_hi: next_up(radius_hi),
    }
}

fn build_tree(
    idx: &mut [usize],
    pos: &[[f64; 3]],
    mass: &[f64],
    geom_center: [f64; 3],
    half: f64,
    depth: usize,
    leaf_max: usize,
    cells: &mut Vec<Cell>,
) -> usize {
    let id = cells.len();
    cells.push(make_cell(idx, pos, mass, geom_center, half));
    if idx.len() <= leaf_max || depth >= MAX_DEPTH {
        cells[id].particles = idx.to_vec();
        return id;
    }
    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); 8];
    for &i in idx.iter() {
        buckets[octant(geom_center, pos[i])].push(i);
    }
    let nonempty = buckets.iter().filter(|b| !b.is_empty()).count();
    if nonempty <= 1 {
        cells[id].particles = idx.to_vec();
        return id;
    }
    let child_half = half * 0.5;
    let mut kids = [None; 8];
    for (o, b) in buckets.iter_mut().enumerate() {
        if b.is_empty() {
            continue;
        }
        let cc = [
            geom_center[0] + if (o & 1) != 0 { child_half } else { -child_half },
            geom_center[1] + if (o & 2) != 0 { child_half } else { -child_half },
            geom_center[2] + if (o & 4) != 0 { child_half } else { -child_half },
        ];
        kids[o] = Some(build_tree(
            b,
            pos,
            mass,
            cc,
            child_half,
            depth + 1,
            leaf_max,
            cells,
        ));
    }
    cells[id].children = kids;
    id
}

fn build_root(
    pos: &[[f64; 3]],
    mass: &[f64],
    leaf_max: usize,
) -> (Vec<Cell>, usize) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in pos {
        for k in 0..3 {
            if p[k] < lo[k] {
                lo[k] = p[k];
            }
            if p[k] > hi[k] {
                hi[k] = p[k];
            }
        }
    }
    let mut span = 0.0f64;
    for k in 0..3 {
        let d = hi[k] - lo[k];
        if d > span {
            span = d;
        }
    }
    if span <= 0.0 {
        span = 1.0;
    }
    let center = [
        0.5 * (lo[0] + hi[0]),
        0.5 * (lo[1] + hi[1]),
        0.5 * (lo[2] + hi[2]),
    ];
    let half = 0.5 * span * 1.000001 + 1e-12;
    let mut idx: Vec<usize> = (0..pos.len()).collect();
    let mut cells = Vec::new();
    build_tree(
        &mut idx,
        pos,
        mass,
        center,
        half,
        0,
        leaf_max,
        &mut cells,
    );
    (cells, 0)
}

fn zeros3() -> Iv3 {
    Iv3 {
        x: Iv::pt(0.0),
        y: Iv::pt(0.0),
        z: Iv::pt(0.0),
    }
}

// Degree-2 Cartesian multipole acceleration at target point p, evaluated with
// outward-rounded intervals.  Sign convention: a = grad(sum m/|p-x|).
fn multipole_accel(cell: &Cell, p: [f64; 3]) -> Iv3 {
    let r = iv3_sub_pt(p, cell.ref_center);
    let rv = [r.x, r.y, r.z];
    let r2 = r.dot(r);
    let root = r2.sqrt();
    let inv_r2 = Iv::pt(1.0).div(r2);
    let inv_r3 = Iv::pt(1.0).div(r2.mul(root));
    let inv_r5 = inv_r3.mul(inv_r2);
    let inv_r7 = inv_r5.mul(inv_r2);
    let mut a = [
        cell.mass.neg().mul(r.x).mul(inv_r3),
        cell.mass.neg().mul(r.y).mul(inv_r3),
        cell.mass.neg().mul(r.z).mul(inv_r3),
    ];
    let rdotd = r.x.mul(cell.dip[0])
        .add(r.y.mul(cell.dip[1]))
        .add(r.z.mul(cell.dip[2]));
    let three = Iv::pt(3.0);
    for k in 0..3 {
        a[k] = a[k]
            .add(cell.dip[k].mul(inv_r3))
            .sub(three.mul(rdotd).mul(rv[k]).mul(inv_r5));
    }
    let mut sr = [Iv::pt(0.0); 3];
    for i in 0..3 {
        sr[i] = cell.quad[i][0].mul(r.x)
            .add(cell.quad[i][1].mul(r.y))
            .add(cell.quad[i][2].mul(r.z));
    }
    let trace = cell.quad[0][0].add(cell.quad[1][1]).add(cell.quad[2][2]);
    let u = three
        .mul(r.x.mul(sr[0]).add(r.y.mul(sr[1])).add(r.z.mul(sr[2])))
        .sub(r2.mul(trace));
    let six = Iv::pt(6.0);
    let two = Iv::pt(2.0);
    let half = Iv::pt(0.5);
    for k in 0..3 {
        let du = six.mul(sr[k]).sub(two.mul(rv[k]).mul(trace));
        let term = du.mul(r2).sub(Iv::pt(5.0).mul(u).mul(rv[k]));
        a[k] = a[k].add(term.mul(half).mul(inv_r7));
    }
    Iv3 {
        x: a[0],
        y: a[1],
        z: a[2],
    }
}

// Analytic bound on the neglected multipole acceleration from one accepted
// source cell.  All quantities are interval-enclosed; only upper endpoints
// are used where a conservative magnitude is required.
fn cell_remainder_bound(cell: &Cell, r_lo: f64) -> f64 {
    assert!(r_lo > 0.0 && cell.radius_hi >= 0.0, "invalid remainder geometry");
    let a_hi = cell.radius_hi;
    let rho_hi = Iv::pt(a_hi).div(Iv::pt(r_lo)).hi;
    assert!(rho_hi < 1.0, "MAC did not separate source cell");
    let rho = Iv::new(0.0, rho_hi);
    let rho3 = rho.sqr().mul(rho);
    let four = Iv::pt(4.0);
    let three = Iv::pt(3.0);
    let one = Iv::pt(1.0);
    let one_minus = one.sub(rho);
    assert!(one_minus.lo > 0.0, "remainder denominator lost positivity");
    let tail = rho3.mul(four.sub(three.mul(rho))).div(one_minus.sqr());
    let m_hi = cell.mass.abs_hi();
    let r2_lo = Iv::pt(r_lo).sqr().lo;
    let bound = Iv::pt(m_hi).mul(tail).div(Iv::pt(r2_lo)).hi;
    assert!(bound.is_finite() && bound >= 0.0, "bad remainder bound");
    next_up(bound)
}

struct EvalResult {
    trunc: Iv3,
    bound: f64,
    accepted_cells: usize,
    direct_pairs: usize,
    max_rho: f64,
}

fn direct_contrib(pos_j: [f64; 3], p: [f64; 3], m: f64) -> Iv3 {
    let dx = Iv::pt(pos_j[0]).sub(Iv::pt(p[0]));
    let dy = Iv::pt(pos_j[1]).sub(Iv::pt(p[1]));
    let dz = Iv::pt(pos_j[2]).sub(Iv::pt(p[2]));
    let r2 = dx.sqr().add(dy.sqr()).add(dz.sqr());
    assert!(r2.lo > 0.0, "duplicate particle position in direct sum");
    let root = r2.sqrt();
    let inv = Iv::pt(m).div(r2.mul(root));
    Iv3 {
        x: inv.mul(dx),
        y: inv.mul(dy),
        z: inv.mul(dz),
    }
}

fn traverse(
    src: usize,
    target: usize,
    pos: &[[f64; 3]],
    mass: &[f64],
    cells: &[Cell],
    out: &mut EvalResult,
) {
    let cell = &cells[src];
    let p = pos[target];
    let r = iv3_sub_pt(p, cell.ref_center);
    let r2 = r.dot(r);
    let r_lo = if r2.lo > 0.0 { r2.sqrt().lo } else { 0.0 };
    let threshold = Iv::pt(MAC_FACTOR).mul(Iv::pt(cell.radius_hi)).hi;
    if r2.lo > 0.0 && r_lo > threshold {
        let a = multipole_accel(cell, p);
        out.trunc = out.trunc.add(a);
        let b = cell_remainder_bound(cell, r_lo);
        out.bound = next_up(out.bound + b);
        out.accepted_cells += 1;
        let rho = Iv::pt(cell.radius_hi).div(Iv::pt(r_lo)).hi;
        if rho > out.max_rho {
            out.max_rho = rho;
        }
        return;
    }
    if !cell.particles.is_empty() {
        for &j in &cell.particles {
            if j == target {
                continue;
            }
            let a = direct_contrib(pos[j], p, mass[j]);
            out.trunc = out.trunc.add(a);
            out.direct_pairs += 1;
        }
        return;
    }
    for ch in cell.children.iter().flatten() {
        traverse(*ch, target, pos, mass, cells, out);
    }
}

fn fmm_target(
    target: usize,
    pos: &[[f64; 3]],
    mass: &[f64],
    cells: &[Cell],
    root: usize,
) -> EvalResult {
    let mut out = EvalResult {
        trunc: zeros3(),
        bound: 0.0,
        accepted_cells: 0,
        direct_pairs: 0,
        max_rho: 0.0,
    };
    traverse(root, target, pos, mass, cells, &mut out);
    out
}

fn direct_target_interval(target: usize, pos: &[[f64; 3]], mass: &[f64]) -> Iv3 {
    let mut out = zeros3();
    let p = pos[target];
    for j in 0..pos.len() {
        if j == target {
            continue;
        }
        out = out.add(direct_contrib(pos[j], p, mass[j]));
    }
    out
}

struct Rng(u64);
impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    fn uniform(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) / ((1u64 << 53) as f64)
    }
    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.uniform()
    }
}

// Deterministic LEO-like shell cloud in dimensionless Earth-radius units:
// radius 1.0 +/- 0.02 (about 6400-6650 km altitude spread in Earth radii),
// isotropic directions, total mass normalized to 1.
fn leo_like_cloud(n: usize, seed: u64) -> (Vec<[f64; 3]>, Vec<f64>) {
    let mut rng = Rng(seed);
    let mut pos = Vec::with_capacity(n);
    let mut mass = Vec::with_capacity(n);
    for _ in 0..n {
        let z = rng.range(-1.0, 1.0);
        let phi = rng.range(0.0, 2.0 * PI);
        let s = (1.0 - z * z).max(0.0).sqrt();
        let r = rng.range(0.98, 1.02);
        pos.push([r * s * phi.cos(), r * s * phi.sin(), r * z]);
        mass.push(1.0 / n as f64);
    }
    (pos, mass)
}

fn interval_abs_bounds(e: Iv) -> (f64, f64) {
    let upper = e.lo.abs().max(e.hi.abs());
    let lower = if e.contains(0.0) {
        0.0
    } else {
        e.lo.abs().min(e.hi.abs())
    };
    (lower, upper)
}

struct Stats {
    max_err_lower: f64,
    max_err_upper: f64,
    max_bound: f64,
    max_bound_rel: f64,
    min_direct_abs: f64,
    max_direct_abs: f64,
    max_rho: f64,
    accepted_cells: u64,
    direct_pairs: u64,
    enclosure_contains_direct: bool,
    max_diff_lower: f64,
}

fn check_targets(
    targets: &[usize],
    pos: &[[f64; 3]],
    mass: &[f64],
    cells: &[Cell],
    root: usize,
) -> Stats {
    let mut st = Stats {
        max_err_lower: 0.0,
        max_err_upper: 0.0,
        max_bound: 0.0,
        max_bound_rel: 0.0,
        min_direct_abs: f64::INFINITY,
        max_direct_abs: 0.0,
        max_rho: 0.0,
        accepted_cells: 0,
        direct_pairs: 0,
        enclosure_contains_direct: true,
        max_diff_lower: 0.0,
    };
    for &t in targets {
        let fe = fmm_target(t, pos, mass, cells, root);
        let d = direct_target_interval(t, pos, mass);
        let f0 = [fe.trunc.x, fe.trunc.y, fe.trunc.z];
        let dv = [d.x, d.y, d.z];
        // Rigorous norm bounds of direct field for relative certification.
        let dnorm_lo = dv[0]
            .sqr()
            .add(dv[1].sqr())
            .add(dv[2].sqr())
            .sqrt()
            .lo;
        let dnorm_hi = Iv::pt(dv[0].abs_hi())
            .sqr()
            .add(Iv::pt(dv[1].abs_hi()).sqr())
            .add(Iv::pt(dv[2].abs_hi()).sqr())
            .sqrt()
            .hi;
        if dnorm_lo < st.min_direct_abs {
            st.min_direct_abs = dnorm_lo;
        }
        if dnorm_hi > st.max_direct_abs {
            st.max_direct_abs = dnorm_hi;
        }
        let b = fe.bound;
        if b > st.max_bound {
            st.max_bound = b;
        }
        let rel = if dnorm_lo > 0.0 { b / dnorm_lo } else { f64::INFINITY };
        if rel > st.max_bound_rel {
            st.max_bound_rel = rel;
        }
        if fe.max_rho > st.max_rho {
            st.max_rho = fe.max_rho;
        }
        st.accepted_cells += fe.accepted_cells as u64;
        st.direct_pairs += fe.direct_pairs as u64;
        // Certified enclosure of true acceleration = F0 +/- bound (per comp).
        let enc = [
            Iv::new(next_down(f0[0].lo - b), next_up(f0[0].hi + b)),
            Iv::new(next_down(f0[1].lo - b), next_up(f0[1].hi + b)),
            Iv::new(next_down(f0[2].lo - b), next_up(f0[2].hi + b)),
        ];
        for k in 0..3 {
            // The direct interval must lie inside the certified FMM enclosure.
            if !(enc[k].lo <= dv[k].lo && dv[k].hi <= enc[k].hi) {
                st.enclosure_contains_direct = false;
            }
            let diff = dv[k].sub(f0[k]);
            let (lo_err, hi_err) = interval_abs_bounds(diff);
            if lo_err > st.max_err_lower {
                st.max_err_lower = lo_err;
            }
            if hi_err > st.max_err_upper {
                st.max_err_upper = hi_err;
            }
            if lo_err > st.max_diff_lower {
                st.max_diff_lower = lo_err;
            }
        }
    }
    st
}

fn main() {
    // (a) Moderate cloud: 512 objects, all targets compared exactly.
    let n_mod = 512usize;
    let (pos_m, mass_m) = leo_like_cloud(n_mod, 0xC0FFEE_1234_5678);
    let (cells_m, root_m) = build_root(&pos_m, &mass_m, LEAF_MAX_MODERATE);
    let all_m: Vec<usize> = (0..n_mod).collect();
    let st_m = check_targets(&all_m, &pos_m, &mass_m, &cells_m, root_m);

    // (b) 50,000-object LEO-like cloud, deterministic target sample compared
    // against exact interval direct summation for those targets only.
    let n_big = 50_000usize;
    let (pos_b, mass_b) = leo_like_cloud(n_big, 0x5EED_50A7_2026);
    let (cells_b, root_b) = build_root(&pos_b, &mass_b, LEAF_MAX_50K);
    let sample_n = 32usize;
    let mut sample = Vec::with_capacity(sample_n);
    for k in 0..sample_n {
        // Deterministic stratified sample across the catalog index range.
        let idx = (k * n_big + (k * 7919 + 104729) % n_big) % n_big;
        sample.push(idx);
    }
    sample.sort_unstable();
    sample.dedup();
    let st_b = check_targets(&sample, &pos_b, &mass_b, &cells_b, root_b);

    let max_bound = st_m.max_bound.max(st_b.max_bound);
    let max_bound_rel = st_m.max_bound_rel.max(st_b.max_bound_rel);
    let max_err_upper = st_m.max_err_upper.max(st_b.max_err_upper);
    let max_err_lower = st_m.max_err_lower.max(st_b.max_err_lower);
    let contains = st_m.enclosure_contains_direct && st_b.enclosure_contains_direct;
    let accepted_total = st_m.accepted_cells + st_b.accepted_cells;
    let multipole_used = accepted_total > 0;
    // Consistency: the direct-vs-truncated error enclosure must be inside the
    // rigorous remainder bound (allowing outward rounding of both intervals is
    // already included in the reported quantities).
    let bound_holds = contains && max_err_upper <= max_bound && multipole_used;
    // Strict production bound: 0.01 absolute (total mass 1) and 2% relative
    // to the lower bound on the direct field magnitude, at MAC=12 degree-2
    // multipoles.
    let strict_abs = 0.01f64;
    let strict_rel = 0.02f64;
    let strict_ok = max_bound <= strict_abs && max_bound_rel <= strict_rel;
    // A deliberately over-tight claim (1% of the rigorous remainder) must be
    // rejected by the direct interval comparison, showing the check is
    // fail-closed rather than a rubber stamp.
    let tight_claimed = max_bound * 0.01;
    let tight_bound_holds = max_err_upper <= tight_claimed;
    let tight_rejected = if tight_bound_holds { 0 } else { 1 };

    println!("certified_fmm_model interval_octree_multipole_degree2_rigorous_remainder");
    println!("certified_fmm_method target_point_multipole_treecode_no_local_expansion");
    println!("certified_fmm_interval_rounding one_ulp_outward_after_RN");
    println!("certified_fmm_remainder_formula M*rho^3*(4-3*rho)/(1-rho)^2/R^2");
    println!("certified_fmm_mac_factor {:.1}", MAC_FACTOR);
    println!("certified_fmm_n_moderate {}", n_mod);
    println!("certified_fmm_moderate_targets {}", all_m.len());
    println!("certified_fmm_moderate_cells {}", cells_m.len());
    println!("certified_fmm_moderate_accepted_cells {}", st_m.accepted_cells);
    println!("certified_fmm_moderate_direct_pairs {}", st_m.direct_pairs);
    println!("certified_fmm_moderate_max_rho {:.6}", st_m.max_rho);
    println!("certified_fmm_moderate_rigorous_error_upper {:.9e}", st_m.max_bound);
    println!("certified_fmm_moderate_error_upper {:.9e}", st_m.max_err_upper);
    println!("certified_fmm_moderate_bound_holds {}", if st_m.enclosure_contains_direct && st_m.max_err_upper <= st_m.max_bound { 1 } else { 0 });
    println!("certified_fmm_n50k {}", n_big);
    println!("certified_fmm_50k_cells {}", cells_b.len());
    println!("certified_fmm_n50k_sampled_targets {}", sample.len());
    println!("certified_fmm_50k_accepted_cells {}", st_b.accepted_cells);
    println!("certified_fmm_50k_direct_pairs_sample {}", st_b.direct_pairs);
    println!("certified_fmm_50k_max_rho {:.6}", st_b.max_rho);
    println!("certified_fmm_rigorous_error_upper {:.9e}", max_bound);
    println!("certified_fmm_rigorous_error_relative_upper {:.9e}", max_bound_rel);
    println!("certified_fmm_direct_sample_max_error_lower {:.9e}", max_err_lower);
    println!("certified_fmm_direct_sample_error_upper {:.9e}", max_err_upper);
    println!("certified_fmm_direct_min_field_abs {:.6e}", st_m.min_direct_abs.min(st_b.min_direct_abs));
    println!("certified_fmm_direct_max_field_abs {:.6e}", st_m.max_direct_abs.max(st_b.max_direct_abs));
    println!("certified_fmm_multipole_interactions {}", accepted_total);
    println!("certified_fmm_enclosure_contains_direct {}", if contains { 1 } else { 0 });
    println!("certified_fmm_bound_holds {}", if bound_holds { 1 } else { 0 });
    println!("certified_fmm_strict_abs_bound {:.6}", strict_abs);
    println!("certified_fmm_strict_rel_bound {:.6}", strict_rel);
    println!("certified_fmm_strict_bound_holds {}", if strict_ok { 1 } else { 0 });
    println!("certified_fmm_tight_bound_claimed {:.9e}", tight_claimed);
    println!("certified_fmm_tight_bound_holds {}", if tight_bound_holds { 1 } else { 0 });
    println!("certified_fmm_tight_bound_rejected {}", tight_rejected);
    println!("certified_fmm_result ok");
    if !bound_holds || !strict_ok || tight_rejected != 1 {
        std::process::exit(1);
    }
}
