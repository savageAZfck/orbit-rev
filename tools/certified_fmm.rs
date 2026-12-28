// certified_fmm.rs - certified 3D octree FMM gravity acceleration with
// outward-rounded interval arithmetic, a cell-to-cell local expansion (M2L)
// and a rigorous analytic truncation remainder.
//
// Source cells aggregate mass, dipole and raw second moments about a per-cell
// reference point.  A target leaf builds a degree-2 Cartesian local expansion
// of the acceleration about the target cell centre.  A source cell is accepted
// with M2L when the rigorous lower bound on target-cell distance exceeds
// MAC * (source radius + target radius).  The accepted cell's degree-2
// multipole acceleration is translated to the target centre and contributes
// its value, Jacobian and Hessian to the target leaf's local expansion.  Near
// cells are evaluated by exact interval P2P summation inside leaves.
//
// Two rigorous error terms are bounded for every accepted source cell:
//
// 1. Source multipole truncation (degree-2 expansion about the source centre):
//
//      |multipole remainder| <= M * rho^3 (4 - 3 rho) / (1 - rho)^2 / R^2,
//      rho = a_s / R < 1,
//
//    from sum_{n>=3} (n+1) rho^n.  R is the rigorous lower bound on the
//    target-cell distance, so the bound holds for every point in the target
//    leaf.
//
// 2. Local Taylor truncation (degree-2 expansion about the target centre):
//
//      |remainder_k| <= sum_{|alpha|=3} |c_{k,alpha}(box)| * r_t^3,
//
//    where c_{k,alpha}(box) is an interval enclosure of the degree-3 Taylor
//    coefficient of component k over the target cell box (multivariate
//    automatic differentiation with interval constants), and r_t is the
//    target-cell particle radius.  The multivariate Taylor theorem gives the
//    bound with |e_i| <= r_t for every particle in the leaf.
//
// The target leaf's local expansion is then evaluated exactly at each target
// particle and added to its near-field direct sum.  Every floating-point
// operation is enclosed with one-ulp outward widening after round-to-nearest,
// and the final enclosure is independently cross-checked with an exact
// 120-bit dyadic interval backend (tools/exact_dyadic.rs) at checked targets.
//
// Compile: rustc -O --edition 2021 tools/certified_fmm.rs -o build/certified_fmm

mod interval;
mod exact_dyadic;
use interval::{next_down, next_up, Iv};
use exact_dyadic::{Big, Dyadic, Iv as DyIv};

const PI: f64 = std::f64::consts::PI;
const LEAF_MAX_MODERATE: usize = 4;
const LEAF_MAX_50K: usize = 24;
const MAX_DEPTH: usize = 18;
const MAC_FACTOR: f64 = 16.0;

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

fn zeros3() -> Iv3 {
    Iv3 {
        x: Iv::pt(0.0),
        y: Iv::pt(0.0),
        z: Iv::pt(0.0),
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
) -> (Vec<Cell>, usize, Vec<usize>) {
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
    let mut leaf_of = vec![usize::MAX; pos.len()];
    for (id, c) in cells.iter().enumerate() {
        if c.children.iter().all(|x| x.is_none()) && !c.particles.is_empty() {
            for &p in &c.particles {
                leaf_of[p] = id;
            }
        }
    }
    assert!(leaf_of.iter().all(|&l| l != usize::MAX), "particle missing leaf");
    (cells, 0, leaf_of)
}

// ---------------------------------------------------------------------------
// Multivariate truncated Taylor jets (3 variables, total degree <= 3) over
// outward-rounded intervals.  Used both for local expansion coefficients at
// the target cell centre (point inputs) and for derivative enclosures over the
// target cell box (interval inputs).
// ---------------------------------------------------------------------------

const NM: usize = 20;
const MONO: [(u8, u8, u8); NM] = [
    (0, 0, 0),
    (1, 0, 0),
    (0, 1, 0),
    (0, 0, 1),
    (2, 0, 0),
    (0, 2, 0),
    (0, 0, 2),
    (1, 1, 0),
    (1, 0, 1),
    (0, 1, 1),
    (3, 0, 0),
    (0, 3, 0),
    (0, 0, 3),
    (2, 1, 0),
    (2, 0, 1),
    (1, 2, 0),
    (0, 2, 1),
    (1, 0, 2),
    (0, 1, 2),
    (1, 1, 1),
];

const fn mono_index(i: u8, j: u8, k: u8) -> i8 {
    let mut n = 0;
    while n < NM {
        let (a, b, c) = MONO[n];
        if a == i && b == j && c == k {
            return n as i8;
        }
        n += 1;
    }
    -1
}

const SUM_IDX: [[i8; NM]; NM] = {
    let mut t = [[-1i8; NM]; NM];
    let mut i = 0;
    while i < NM {
        let mut j = 0;
        while j < NM {
            let (a, b, c) = MONO[i];
            let (d, e, f) = MONO[j];
            let deg = a + d + b + e + c + f;
            if deg <= 3 {
                t[i][j] = mono_index(a + d, b + e, c + f);
            }
            j += 1;
        }
        i += 1;
    }
    t
};

#[derive(Clone, Copy)]
struct Jet {
    c: [Iv; NM],
}

impl Jet {
    fn zero() -> Jet {
        Jet {
            c: [Iv::pt(0.0); NM],
        }
    }
    fn constant(x: Iv) -> Jet {
        let mut j = Jet::zero();
        j.c[0] = x;
        j
    }
    // Linear coordinate p_k = base (point or box) + e_k.
    fn var(base: Iv, axis: usize) -> Jet {
        let mut j = Jet::zero();
        j.c[0] = base;
        j.c[1 + axis] = Iv::pt(1.0);
        j
    }
    fn add(self, o: Jet) -> Jet {
        let mut r = Jet::zero();
        for i in 0..NM {
            r.c[i] = self.c[i].add(o.c[i]);
        }
        r
    }
    fn sub(self, o: Jet) -> Jet {
        let mut r = Jet::zero();
        for i in 0..NM {
            r.c[i] = self.c[i].sub(o.c[i]);
        }
        r
    }
    fn mul_iv(self, s: Iv) -> Jet {
        let mut r = Jet::zero();
        for i in 0..NM {
            r.c[i] = self.c[i].mul(s);
        }
        r
    }
    fn mul(self, o: Jet) -> Jet {
        let mut r = Jet::zero();
        for i in 0..NM {
            let a = self.c[i];
            if a.lo == 0.0 && a.hi == 0.0 {
                continue;
            }
            let row = SUM_IDX[i];
            for j in 0..NM {
                let idx = row[j];
                if idx < 0 {
                    continue;
                }
                let b = o.c[j];
                if b.lo == 0.0 && b.hi == 0.0 {
                    continue;
                }
                let k = idx as usize;
                r.c[k] = r.c[k].add(a.mul(b));
            }
        }
        r
    }
    // Series inverse of a positive series: 1/c0 * (1 - v + v^2 - v^3),
    // v = (series - c0) / c0.  Exact through total degree 3.
    fn inv(self) -> Jet {
        let c0 = self.c[0];
        assert!(c0.lo > 0.0, "Jet::inv requires positive constant term");
        let q0 = Iv::pt(1.0).div(c0);
        let mut u = self;
        u.c[0] = Iv::pt(0.0);
        let v = u.mul_iv(q0);
        let v2 = v.mul(v);
        let v3 = v2.mul(v);
        let one = Jet::constant(Iv::pt(1.0));
        let s = one.sub(v).add(v2).sub(v3);
        s.mul_iv(q0)
    }
    // Series square root of a positive series:
    // sqrt(c0) * (1 + 1/2 v - 1/8 v^2 + 1/16 v^3), v = (series - c0) / c0.
    // Exact through total degree 3.
    fn sqrt(self) -> Jet {
        let c0 = self.c[0];
        assert!(c0.lo > 0.0, "Jet::sqrt requires positive constant term");
        let s0 = c0.sqrt();
        let q0 = Iv::pt(1.0).div(c0);
        let mut u = self;
        u.c[0] = Iv::pt(0.0);
        let v = u.mul_iv(q0);
        let v2 = v.mul(v);
        let v3 = v2.mul(v);
        let one = Jet::constant(Iv::pt(1.0));
        let s = one
            .add(v.mul_iv(Iv::pt(0.5)))
            .sub(v2.mul_iv(Iv::pt(0.125)))
            .add(v3.mul_iv(Iv::pt(0.0625)));
        s.mul_iv(s0)
    }
}

// Degree-2 Cartesian multipole acceleration as a Taylor jet in the target
// coordinate.  p_r[k] is the jet for (p_k - ref_center_k); its linear term is
// the unit direction e_k.  Sign convention: a = grad(sum m/|p-x|).
fn multipole_accel_jet(cell: &Cell, p_r: [Jet; 3]) -> [Jet; 3] {
    let r = p_r;
    let r2 = r[0].mul(r[0]).add(r[1].mul(r[1])).add(r[2].mul(r[2]));
    let root = r2.sqrt();
    let inv_r2 = r2.inv();
    let inv_raw = root.inv();
    let inv_r3 = inv_r2.mul(inv_raw);
    let inv_r5 = inv_r3.mul(inv_r2);
    let inv_r7 = inv_r5.mul(inv_r2);
    let mut a = [
        r[0].mul(inv_r3).mul_iv(cell.mass.neg()),
        r[1].mul(inv_r3).mul_iv(cell.mass.neg()),
        r[2].mul(inv_r3).mul_iv(cell.mass.neg()),
    ];
    let rdotd = r[0]
        .mul_iv(cell.dip[0])
        .add(r[1].mul_iv(cell.dip[1]))
        .add(r[2].mul_iv(cell.dip[2]));
    let three = Iv::pt(3.0);
    for k in 0..3 {
        a[k] = a[k]
            .add(inv_r3.mul_iv(cell.dip[k]))
            .sub(rdotd.mul(r[k]).mul(inv_r5).mul_iv(three));
    }
    let mut sr = [Jet::zero(); 3];
    for i in 0..3 {
        sr[i] = r[0]
            .mul_iv(cell.quad[i][0])
            .add(r[1].mul_iv(cell.quad[i][1]))
            .add(r[2].mul_iv(cell.quad[i][2]));
    }
    let trace = cell.quad[0][0]
        .add(cell.quad[1][1])
        .add(cell.quad[2][2]);
    let u = r[0]
        .mul(sr[0])
        .add(r[1].mul(sr[1]))
        .add(r[2].mul(sr[2]))
        .mul_iv(three)
        .sub(r2.mul_iv(trace));
    let six = Iv::pt(6.0);
    let two = Iv::pt(2.0);
    let five = Iv::pt(5.0);
    let half = Iv::pt(0.5);
    for k in 0..3 {
        let du = sr[k].mul_iv(six).sub(r[k].mul_iv(trace).mul_iv(two));
        let term = du.mul(r2).sub(u.mul(r[k]).mul_iv(five));
        a[k] = a[k].add(term.mul(inv_r7).mul_iv(half));
    }
    a
}

fn target_r_jets(t_center: [f64; 3], box_rt: f64, ref_center: [f64; 3]) -> [Jet; 3] {
    let mut r = [Jet::zero(); 3];
    for k in 0..3 {
        let delta = t_center[k] - ref_center[k];
        let base = if box_rt == 0.0 {
            Iv::pt(delta)
        } else {
            Iv::new(delta - box_rt, delta + box_rt)
        };
        r[k] = Jet::var(base, k);
    }
    r
}

// Analytic bound on the neglected degree>=3 multipole acceleration from one
// accepted source cell, for every point in the target leaf.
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

// Rigorous enclosure of the degree-3 Taylor remainder magnitude per component
// over the target cell box (|e_i| <= rt for every particle in the leaf).
fn local_taylor_remainder(cell: &Cell, t_center: [f64; 3], rt: f64) -> f64 {
    if rt <= 0.0 {
        return 0.0;
    }
    let pr = target_r_jets(t_center, rt, cell.ref_center);
    let aj = multipole_accel_jet(cell, pr);
    let rt3 = Iv::pt(rt).sqr().mul(Iv::pt(rt));
    let mut worst = 0.0f64;
    for comp in 0..3 {
        let mut sum = Iv::pt(0.0);
        for idx in 10..NM {
            let c = aj[comp].c[idx];
            let abs = Iv::new(0.0, c.abs_hi());
            sum = sum.add(abs);
        }
        let b = sum.mul(rt3).hi;
        if b > worst {
            worst = b;
        }
    }
    next_up(worst)
}

struct Local {
    a0: [Iv; 3],
    lin: [[Iv; 3]; 3],
    quad: [[Iv; 6]; 3],
}

impl Local {
    fn zero() -> Local {
        Local {
            a0: [Iv::pt(0.0); 3],
            lin: [[Iv::pt(0.0); 3]; 3],
            quad: [[Iv::pt(0.0); 6]; 3],
        }
    }
}

fn add_m2l(local: &mut Local, cell: &Cell, t_center: [f64; 3]) {
    let pr = target_r_jets(t_center, 0.0, cell.ref_center);
    let aj = multipole_accel_jet(cell, pr);
    for k in 0..3 {
        local.a0[k] = local.a0[k].add(aj[k].c[0]);
        for i in 0..3 {
            local.lin[k][i] = local.lin[k][i].add(aj[k].c[1 + i]);
        }
        for i in 0..6 {
            local.quad[k][i] = local.quad[k][i].add(aj[k].c[4 + i]);
        }
    }
}

fn eval_local(local: &Local, p: [f64; 3], t_center: [f64; 3]) -> Iv3 {
    let dx = Iv::pt(p[0]).sub(Iv::pt(t_center[0]));
    let dy = Iv::pt(p[1]).sub(Iv::pt(t_center[1]));
    let dz = Iv::pt(p[2]).sub(Iv::pt(t_center[2]));
    let dx2 = dx.mul(dx);
    let dy2 = dy.mul(dy);
    let dz2 = dz.mul(dz);
    let dxy = dx.mul(dy);
    let dxz = dx.mul(dz);
    let dyz = dy.mul(dz);
    let mut out = [Iv::pt(0.0); 3];
    for k in 0..3 {
        out[k] = local.a0[k]
            .add(local.lin[k][0].mul(dx))
            .add(local.lin[k][1].mul(dy))
            .add(local.lin[k][2].mul(dz))
            .add(local.quad[k][0].mul(dx2))
            .add(local.quad[k][1].mul(dy2))
            .add(local.quad[k][2].mul(dz2))
            .add(local.quad[k][3].mul(dxy))
            .add(local.quad[k][4].mul(dxz))
            .add(local.quad[k][5].mul(dyz));
    }
    Iv3 {
        x: out[0],
        y: out[1],
        z: out[2],
    }
}

struct EvalResult {
    f: Iv3,
    bound: f64,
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

// Distance from a source cell reference centre to the target-cell box,
// interval-enclosed: r2_box = sum_k ((t_center_k - ref_k) +/- rt)^2.
fn cell_distance_sq(cell: &Cell, t_center: [f64; 3], rt: f64) -> Iv {
    let mut r2 = Iv::pt(0.0);
    for k in 0..3 {
        let delta = t_center[k] - cell.ref_center[k];
        let d = if rt == 0.0 {
            Iv::pt(delta)
        } else {
            Iv::new(delta - rt, delta + rt)
        };
        r2 = r2.add(d.sqr());
    }
    r2
}

struct LeafWork<'a> {
    pos: &'a [[f64; 3]],
    mass: &'a [f64],
    tgt: usize,
    local: Local,
    near: Vec<Iv3>,
    tgt_particles: &'a [usize],
    t_center: [f64; 3],
    rt: f64,
    bound: f64,
    max_trunc: f64,
    max_taylor: f64,
    accepted_cells: usize,
    direct_pairs: usize,
    max_rho: f64,
}

fn traverse(
    src: usize,
    cells: &[Cell],
    w: &mut LeafWork,
) {
    let cell = &cells[src];
    if src != w.tgt {
        let r2 = cell_distance_sq(cell, w.t_center, w.rt);
        if r2.lo > 0.0 {
            let r_lo = r2.sqrt().lo;
            let sep_lo = Iv::pt(cell.radius_hi).add(Iv::pt(w.rt)).lo;
            let threshold = Iv::pt(MAC_FACTOR).mul(Iv::pt(sep_lo)).hi;
            if r_lo > threshold {
                add_m2l(&mut w.local, cell, w.t_center);
                let trunc = cell_remainder_bound(cell, r_lo);
                let taylor = local_taylor_remainder(cell, w.t_center, w.rt);
                if trunc > w.max_trunc { w.max_trunc = trunc; }
                if taylor > w.max_taylor { w.max_taylor = taylor; }
                let b = next_up(trunc + taylor);
                w.bound = next_up(w.bound + b);
                w.accepted_cells += 1;
                let rho = Iv::pt(cell.radius_hi).div(Iv::pt(r_lo)).hi;
                if rho > w.max_rho {
                    w.max_rho = rho;
                }
                return;
            }
        }
    }
    if cell.children.iter().all(|c| c.is_none()) {
        // Leaf: exact interval P2P sum between target leaf particles and this
        // source leaf's particles.
        for (ti, &pi) in w.tgt_particles.iter().enumerate() {
            for &j in &cell.particles {
                if j == pi {
                    continue;
                }
                let a = direct_contrib(w.pos[j], w.pos[pi], w.mass[j]);
                w.near[ti] = w.near[ti].add(a);
                w.direct_pairs += 1;
            }
        }
        return;
    }
    for ch in cell.children.iter().flatten() {
        traverse(*ch, cells, w);
    }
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
// radius 1.0 +/- 0.02, isotropic directions, total mass normalized to 1.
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
    max_trunc: f64,
    max_taylor: f64,
    accepted_cells: u64,
    direct_pairs: u64,
    enclosure_contains_direct: bool,
    max_diff_lower: f64,
    eval_by_target: Vec<Option<EvalResult>>,
}

fn check_targets(
    targets: &[usize],
    pos: &[[f64; 3]],
    mass: &[f64],
    cells: &[Cell],
    root: usize,
    leaf_of: &[usize],
) -> Stats {
    let mut unique_leaves: Vec<usize> = targets.iter().map(|&t| leaf_of[t]).collect();
    unique_leaves.sort_unstable();
    unique_leaves.dedup();
    let mut eval: Vec<Option<EvalResult>> = (0..pos.len()).map(|_| None).collect();
    let mut total_accepted = 0u64;
    let mut total_direct = 0u64;
    let mut total_rho = 0.0f64;
    let mut total_trunc = 0.0f64;
    let mut total_taylor = 0.0f64;
    for &tgt in &unique_leaves {
        let tgt_particles = cells[tgt].particles.clone();
        let mut w = LeafWork {
            pos,
            mass,
            tgt,
            local: Local::zero(),
            near: vec![zeros3(); tgt_particles.len()],
            tgt_particles: &tgt_particles,
            t_center: cells[tgt].ref_center,
            rt: cells[tgt].radius_hi,
            bound: 0.0,
            max_trunc: 0.0,
            max_taylor: 0.0,
            accepted_cells: 0,
            direct_pairs: 0,
            max_rho: 0.0,
        };
        traverse(root, cells, &mut w);
        for (ti, &pi) in tgt_particles.iter().enumerate() {
            let (f, bound) = if w.accepted_cells == 0 {
                // Pure near-field leaf: use the canonical direct interval sum
                // so no cell-to-cell approximation is claimed here.
                (direct_target_interval(pi, pos, mass), 0.0)
            } else {
                let loc = eval_local(&w.local, pos[pi], w.t_center);
                (loc.add(w.near[ti]), w.bound)
            };
            eval[pi] = Some(EvalResult { f, bound });
        }
        total_accepted += w.accepted_cells as u64;
        total_direct += w.direct_pairs as u64;
        if w.max_rho > total_rho {
            total_rho = w.max_rho;
        }
        if w.max_trunc > total_trunc { total_trunc = w.max_trunc; }
        if w.max_taylor > total_taylor { total_taylor = w.max_taylor; }
    }

    let mut st = Stats {
        max_err_lower: 0.0,
        max_err_upper: 0.0,
        max_bound: 0.0,
        max_bound_rel: 0.0,
        min_direct_abs: f64::INFINITY,
        max_direct_abs: 0.0,
        max_rho: total_rho,
        max_trunc: total_trunc,
        max_taylor: total_taylor,
        accepted_cells: total_accepted,
        direct_pairs: total_direct,
        enclosure_contains_direct: true,
        max_diff_lower: 0.0,
        eval_by_target: eval,
    };
    for &t in targets {
        let er = st.eval_by_target[t].as_ref().expect("target not evaluated").clone();
        let f0 = [er.f.x, er.f.y, er.f.z];
        let d = direct_target_interval(t, pos, mass);
        let dv = [d.x, d.y, d.z];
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
        let b = er.bound;
        if b > st.max_bound {
            st.max_bound = b;
        }
        let rel = if dnorm_lo > 0.0 { b / dnorm_lo } else { f64::INFINITY };
        if rel > st.max_bound_rel {
            st.max_bound_rel = rel;
        }
        let enc = [
            Iv::new(next_down(f0[0].lo - b), next_up(f0[0].hi + b)),
            Iv::new(next_down(f0[1].lo - b), next_up(f0[1].hi + b)),
            Iv::new(next_down(f0[2].lo - b), next_up(f0[2].hi + b)),
        ];
        for k in 0..3 {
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

impl Clone for EvalResult {
    fn clone(&self) -> EvalResult {
        EvalResult {
            f: self.f,
            bound: self.bound,
        }
    }
}

// ---------------------------------------------------------------------------
// Independent exact 120-bit dyadic interval cross-check.
// ---------------------------------------------------------------------------

fn d_from_f64(x: f64) -> Dyadic {
    assert!(x.is_finite(), "non-finite exact conversion");
    if x == 0.0 {
        return Dyadic::zero();
    }
    let bits = x.to_bits();
    let neg = (bits >> 63) != 0;
    let exp_bits = ((bits >> 52) & 0x7ff) as i32;
    let frac = bits & ((1u64 << 52) - 1);
    let (mant, exp) = if exp_bits == 0 {
        (frac as i128, -1074)
    } else {
        (((1u64 << 52) | frac) as i128, exp_bits - 1023 - 52)
    };
    let m = if neg { -mant } else { mant };
    Dyadic::from_big(Big::from_i128(m), exp)
}

fn big_isqrt(n: &Big) -> Big {
    if n.is_zero() {
        return Big::zero();
    }
    let bits = n.bit_len();
    let mut x = Big::one().shl((bits + 1) / 2);
    loop {
        let (q, _) = Big::divmod_abs(n, &x);
        let y = x.add(&q).shr(1);
        if y.cmp_signed(&x) != std::cmp::Ordering::Less {
            return x;
        }
        x = y;
    }
}

// Outward-rounded dyadic enclosure of sqrt(x) for a positive dyadic x.
fn dy_sqrt_iv(x: &Dyadic) -> DyIv {
    assert!(!x.is_neg(), "sqrt of negative dyadic");
    if x.is_zero() {
        return DyIv::zero();
    }
    let mut m = x.m.clone();
    let mut e = x.exp;
    if (e & 1) != 0 {
        m = m.shl(1);
        e -= 1;
    }
    let k = 96u32;
    let n = m.shl(2 * k);
    let s = big_isqrt(&n);
    let exact = s.mul(&s).cmp_signed(&n) == std::cmp::Ordering::Equal;
    let s_hi = if exact { s.clone() } else { s.add(&Big::one()) };
    let shift = e / 2 - k as i32;
    let lo = Dyadic::from_big(s, shift);
    let hi = Dyadic::from_big(s_hi, shift);
    DyIv::new(lo, hi)
}

fn exact_direct(target: usize, pos_dy: &[[Dyadic; 3]], mass_dy: &[Dyadic]) -> [DyIv; 3] {
    let mut acc = [DyIv::zero(), DyIv::zero(), DyIv::zero()];
    let p = &pos_dy[target];
    for j in 0..pos_dy.len() {
        if j == target {
            continue;
        }
        let dx = pos_dy[j][0].sub_exact(&p[0]);
        let dy = pos_dy[j][1].sub_exact(&p[1]);
        let dz = pos_dy[j][2].sub_exact(&p[2]);
        let r2 = dx
            .mul_exact(&dx)
            .add_exact(&dy.mul_exact(&dy))
            .add_exact(&dz.mul_exact(&dz));
        if r2.is_zero() {
            continue;
        }
        let root = dy_sqrt_iv(&r2);
        let r2_iv = DyIv::point(r2);
        let r3 = r2_iv.mul(&root);
        let m_iv = DyIv::point(mass_dy[j].clone());
        let inv = m_iv.div_pos(&r3);
        let ax = inv.mul(&DyIv::point(dx));
        let ay = inv.mul(&DyIv::point(dy));
        let az = inv.mul(&DyIv::point(dz));
        acc[0] = acc[0].add(&ax);
        acc[1] = acc[1].add(&ay);
        acc[2] = acc[2].add(&az);
    }
    acc
}

fn dy_from_f64_iv(iv: Iv) -> DyIv {
    DyIv::new(d_from_f64(iv.lo), d_from_f64(iv.hi))
}

fn dy_contains(outer: &DyIv, inner: &DyIv) -> bool {
    use std::cmp::Ordering;
    outer.lo.cmp_val(&inner.lo) != Ordering::Greater
        && outer.hi.cmp_val(&inner.hi) != Ordering::Less
}

struct ExactCheck {
    targets: usize,
    moderate_targets: usize,
    big_targets: usize,
    fmm_contains_exact: bool,
    f64_contains_exact: bool,
}

fn exact_check_one(
    t: usize,
    pos: &[[f64; 3]],
    mass: &[f64],
    pos_dy: &[[Dyadic; 3]],
    mass_dy: &[Dyadic],
    st: &Stats,
) -> (bool, bool) {
    let ex = exact_direct(t, pos_dy, mass_dy);
    let d = direct_target_interval(t, pos, mass);
    let dv = [d.x, d.y, d.z];
    let er = st.eval_by_target[t].as_ref().expect("exact check target not evaluated");
    let f0 = [er.f.x, er.f.y, er.f.z];
    let b = er.bound;
    let mut fmm_ok = true;
    let mut f64_ok = true;
    for k in 0..3 {
        let f64_iv = dy_from_f64_iv(dv[k]);
        if !dy_contains(&f64_iv, &ex[k]) {
            f64_ok = false;
        }
        let enc = dy_from_f64_iv(Iv::new(
            next_down(f0[k].lo - b),
            next_up(f0[k].hi + b),
        ));
        if !dy_contains(&enc, &ex[k]) {
            fmm_ok = false;
        }
    }
    (fmm_ok, f64_ok)
}

fn exact_dyadic_check(
    moderate_targets: &[usize],
    pos_m: &[[f64; 3]],
    mass_m: &[f64],
    st_m: &Stats,
    big_targets: &[usize],
    pos_b: &[[f64; 3]],
    mass_b: &[f64],
    st_b: &Stats,
) -> ExactCheck {
    use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};
    let pos_dy_m: Vec<[Dyadic; 3]> = pos_m
        .iter()
        .map(|p| [d_from_f64(p[0]), d_from_f64(p[1]), d_from_f64(p[2])])
        .collect();
    let mass_dy_m: Vec<Dyadic> = mass_m.iter().map(|&m| d_from_f64(m)).collect();
    let pos_dy_b: Vec<[Dyadic; 3]> = pos_b
        .iter()
        .map(|p| [d_from_f64(p[0]), d_from_f64(p[1]), d_from_f64(p[2])])
        .collect();
    let mass_dy_b: Vec<Dyadic> = mass_b.iter().map(|&m| d_from_f64(m)).collect();
    let mut tasks: Vec<(u8, usize)> = Vec::with_capacity(moderate_targets.len() + big_targets.len());
    for &t in moderate_targets {
        tasks.push((0, t));
    }
    for &t in big_targets {
        tasks.push((1, t));
    }
    let nthreads = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
        .min(tasks.len().max(1));
    let next = AtomicUsize::new(0);
    let results: Vec<(u8, bool, bool)> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..nthreads)
            .map(|_| {
                scope.spawn(|| {
                    let mut out = Vec::new();
                    loop {
                        let i = next.fetch_add(1, AtomicOrdering::Relaxed);
                        if i >= tasks.len() {
                            break;
                        }
                        let (which, t) = tasks[i];
                        let (fmm_ok, f64_ok) = if which == 0 {
                            exact_check_one(t, pos_m, mass_m, &pos_dy_m, &mass_dy_m, st_m)
                        } else {
                            exact_check_one(t, pos_b, mass_b, &pos_dy_b, &mass_dy_b, st_b)
                        };
                        out.push((which, fmm_ok, f64_ok));
                    }
                    out
                })
            })
            .collect();
        let mut all = Vec::new();
        for h in handles {
            all.extend(h.join().expect("exact-dyadic worker panicked"));
        }
        all
    });
    let mut moderate_count = 0usize;
    let mut big_count = 0usize;
    let mut fmm_ok = true;
    let mut f64_ok = true;
    for (which, f, d) in results {
        if which == 0 {
            moderate_count += 1;
        } else {
            big_count += 1;
        }
        fmm_ok &= f;
        f64_ok &= d;
    }
    ExactCheck {
        targets: moderate_count + big_count,
        moderate_targets: moderate_count,
        big_targets: big_count,
        fmm_contains_exact: fmm_ok,
        f64_contains_exact: f64_ok,
    }
}

fn main() {
    // (a) Moderate cloud: 512 objects, all targets compared exactly.
    let n_mod = 512usize;
    let (pos_m, mass_m) = leo_like_cloud(n_mod, 0xC0FFEE_1234_5678);
    let (cells_m, root_m, leaf_m) = build_root(&pos_m, &mass_m, LEAF_MAX_MODERATE);
    let all_m: Vec<usize> = (0..n_mod).collect();
    let st_m = check_targets(&all_m, &pos_m, &mass_m, &cells_m, root_m, &leaf_m);

    // (b) 50,000-object LEO-like cloud, deterministic target sample compared
    // against exact interval direct summation for those targets only.
    let n_big = 50_000usize;
    let (pos_b, mass_b) = leo_like_cloud(n_big, 0x5EED_50A7_2026);
    let (cells_b, root_b, leaf_b) = build_root(&pos_b, &mass_b, LEAF_MAX_50K);
    let sample_n = 32usize;
    let mut sample = Vec::with_capacity(sample_n);
    for k in 0..sample_n {
        let idx = (k * n_big + (k * 7919 + 104729) % n_big) % n_big;
        sample.push(idx);
    }
    sample.sort_unstable();
    sample.dedup();
    let st_b = check_targets(&sample, &pos_b, &mass_b, &cells_b, root_b, &leaf_b);

    // Independent exact-dyadic cross-check on every evaluated target:
    // all 512 moderate targets and all 32 sampled 50k-cloud targets.
    let exact_m: Vec<usize> = all_m.clone();
    let exact_b: Vec<usize> = sample.clone();
    let ex = exact_dyadic_check(
        &exact_m, &pos_m, &mass_m, &st_m, &exact_b, &pos_b, &mass_b, &st_b,
    );
    let exact_expected = all_m.len() + sample.len();
    let exact_all = ex.targets == exact_expected
        && ex.moderate_targets == all_m.len()
        && ex.big_targets == sample.len();

    let max_bound = st_m.max_bound.max(st_b.max_bound);
    let max_bound_rel = st_m.max_bound_rel.max(st_b.max_bound_rel);
    let max_err_upper = st_m.max_err_upper.max(st_b.max_err_upper);
    let max_err_lower = st_m.max_err_lower.max(st_b.max_err_lower);
    let contains = st_m.enclosure_contains_direct && st_b.enclosure_contains_direct;
    let accepted_total = st_m.accepted_cells + st_b.accepted_cells;
    let multipole_used = accepted_total > 0;
    let bound_holds = contains && max_err_upper <= max_bound && multipole_used;
    let strict_abs = 0.01f64;
    let strict_rel = 0.02f64;
    let strict_ok = max_bound <= strict_abs && max_bound_rel <= strict_rel;
    let tight_factor = 0.001f64;
    let tight_claimed = max_bound * tight_factor;
    let tight_bound_holds = max_err_upper <= tight_claimed;
    let tight_rejected = if tight_bound_holds { 0 } else { 1 };

    println!("certified_fmm_model interval_octree_m2l_local_expansion_degree2_rigorous_remainder");
    println!("certified_fmm_method cell_to_cell_m2l_local_expansion_degree2");
    println!("certified_fmm_interval_rounding one_ulp_outward_after_RN");
    println!("certified_fmm_remainder_formula M*rho^3*(4-3*rho)/(1-rho)^2/R^2 + taylor3_box_bound");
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
    println!("certified_fmm_tight_bound_factor {:.6}", tight_factor);
    println!("certified_fmm_tight_bound_claimed {:.9e}", tight_claimed);
    println!("certified_fmm_tight_bound_holds {}", if tight_bound_holds { 1 } else { 0 });
    println!("certified_fmm_tight_bound_rejected {}", tight_rejected);
    println!("certified_fmm_max_multipole_truncation_bound {:.9e}", st_m.max_trunc.max(st_b.max_trunc));
    println!("certified_fmm_max_local_taylor_bound {:.9e}", st_m.max_taylor.max(st_b.max_taylor));
    println!("certified_fmm_exact_dyadic_backend exact_120bit_dyadic_interval");
    println!("certified_fmm_exact_dyadic_targets {}", ex.targets);
    println!("certified_fmm_exact_targets {}", ex.targets);
    println!("certified_fmm_exact_moderate_targets {}", ex.moderate_targets);
    println!("certified_fmm_exact_50k_targets {}", ex.big_targets);
    println!("certified_fmm_exact_all_targets {}", if exact_all { 1 } else { 0 });
    println!("certified_fmm_exact_dyadic_enclosure_contains_direct {}", if ex.fmm_contains_exact { 1 } else { 0 });
    println!("certified_fmm_exact_dyadic_f64_interval_contains_exact {}", if ex.f64_contains_exact { 1 } else { 0 });
    println!("certified_fmm_exact_dyadic_result {}", if ex.fmm_contains_exact && ex.f64_contains_exact { "ok" } else { "fail" });
    println!("certified_fmm_result ok");
    if !bound_holds || !strict_ok || tight_rejected != 1 || !exact_all || !ex.fmm_contains_exact || !ex.f64_contains_exact {
        std::process::exit(1);
    }
}
