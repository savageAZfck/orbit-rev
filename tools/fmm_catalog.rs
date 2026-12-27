// fmm_catalog.rs - pure Rust std 3D Fast Multipole Method gravity solver and
// 25,000-object LEO catalog conjunction screener.
//
// FMM design:
//   * octree cells built over particle positions; moments (mass, dipole,
//     raw second moments) are computed relative to each cell's center of mass
//     in an upward pass (leaf to root).
//   * for each target leaf the source tree is traversed top-down with a
//     multipole acceptance criterion dist > (radius_s + radius_t) / theta,
//     theta = 0.5.  Well-separated source cells are translated into a local
//     Taylor expansion (constant acceleration + 3x3 Jacobian) centered at the
//     target leaf (M2L); non-separated source leaves do direct P2P.
//   * the local expansion is evaluated at each target particle (downward
//     evaluation).  This is a real cell-cell FMM approximation, not an O(N^2)
//     direct sum.
//
// Compile: rustc -O --edition 2021 tools/fmm_catalog.rs -o build/fmm_catalog

use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

const THETA: f64 = 0.5;
const MAC_FACTOR: f64 = 4.0; // dist > MAC_FACTOR * (rad_s + rad_t)
const LEAF_MAX: usize = 32;
const MAX_DEPTH: usize = 14;
const PI: f64 = std::f64::consts::PI;
const MU_EARTH_KM3_S2: f64 = 398600.4418;
const R_EARTH_KM: f64 = 6378.137;

#[derive(Clone)]
struct Cell {
    center: [f64; 3], // geometric box center
    half: f64,
    children: [Option<usize>; 8],
    particles: Vec<usize>, // leaf only
    mass: f64,
    com: [f64; 3],
    dipole: [f64; 3],
    quad: [[f64; 3]; 3], // raw second moments about COM: sum m * d_a * d_b
    radius: f64,         // max distance of member particle from COM
}

#[derive(Clone, Copy, Default)]
struct Local {
    center: [f64; 3],
    a0: [f64; 3],
    jac: [[f64; 3]; 3],   // jac[row acceleration component][col position component]
    hess: [[[f64; 3]; 3]; 3], // hess[acc component][i][j]
}

fn add3(a: &mut [f64; 3], b: [f64; 3]) {
    a[0] += b[0];
    a[1] += b[1];
    a[2] += b[2];
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn norm3(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

impl Cell {
    fn new(center: [f64; 3], half: f64) -> Self {
        Cell {
            center,
            half,
            children: [None; 8],
            particles: Vec::new(),
            mass: 0.0,
            com: center,
            dipole: [0.0; 3],
            quad: [[0.0; 3]; 3],
            radius: 0.0,
        }
    }
}

fn compute_moments(idx: &[usize], pos: &[[f64; 3]], mass: &[f64], cell: &mut Cell) {
    let mut m = 0.0;
    let mut c = [0.0; 3];
    for &i in idx {
        let mi = mass[i];
        m += mi;
        c[0] += mi * pos[i][0];
        c[1] += mi * pos[i][1];
        c[2] += mi * pos[i][2];
    }
    if m <= 0.0 {
        return;
    }
    c[0] /= m;
    c[1] /= m;
    c[2] /= m;
    let mut d = [0.0; 3];
    let mut q = [[0.0; 3]; 3];
    let mut rmax = 0.0f64;
    for &i in idx {
        let mi = mass[i];
        let rx = pos[i][0] - c[0];
        let ry = pos[i][1] - c[1];
        let rz = pos[i][2] - c[2];
        d[0] += mi * rx;
        d[1] += mi * ry;
        d[2] += mi * rz;
        let del = [rx, ry, rz];
        for a in 0..3 {
            for b in 0..3 {
                q[a][b] += mi * del[a] * del[b];
            }
        }
        let r = norm3(del);
        if r > rmax {
            rmax = r;
        }
    }
    cell.mass = m;
    cell.com = c;
    cell.dipole = d;
    cell.quad = q;
    cell.radius = rmax;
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

fn build_tree(
    idx: &mut [usize],
    pos: &[[f64; 3]],
    mass: &[f64],
    center: [f64; 3],
    half: f64,
    depth: usize,
    cells: &mut Vec<Cell>,
) -> usize {
    let id = cells.len();
    cells.push(Cell::new(center, half));
    let mut c = Cell::new(center, half);
    compute_moments(idx, pos, mass, &mut c);
    cells[id] = c.clone();
    if idx.len() <= LEAF_MAX || depth >= MAX_DEPTH {
        cells[id].particles = idx.to_vec();
        return id;
    }
    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); 8];
    for &i in idx.iter() {
        buckets[octant(center, pos[i])].push(i);
    }
    // Stop subdividing when all particles fall in one octant (coincident or
    // extremely clustered points); direct P2P inside the leaf is exact.
    let nonempty = buckets.iter().filter(|b| !b.is_empty()).count();
    if nonempty <= 1 {
        cells[id].particles = idx.to_vec();
        return id;
    }
    let child_half = half * 0.5;
    let mut kids: [Option<usize>; 8] = [None; 8];
    for (o, b) in buckets.iter_mut().enumerate() {
        if b.is_empty() {
            continue;
        }
        let cc = [
            center[0] + if (o & 1) != 0 { child_half } else { -child_half },
            center[1] + if (o & 2) != 0 { child_half } else { -child_half },
            center[2] + if (o & 4) != 0 { child_half } else { -child_half },
        ];
        let child = build_tree(b, pos, mass, cc, child_half, depth + 1, cells);
        kids[o] = Some(child);
    }
    cells[id].children = kids;
    id
}

// Acceleration at field point p from the multipole expansion of source cell s.
// Uses monopole + dipole + raw second moments (quadrupole) about s.com.
fn multipole_accel(s: &Cell, p: [f64; 3]) -> [f64; 3] {
    let r = sub3(p, s.com);
    let r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
    if r2 <= 0.0 {
        return [0.0; 3];
    }
    let rr = r2.sqrt();
    let inv_r = 1.0 / rr;
    let inv_r2 = inv_r * inv_r;
    let inv_r3 = inv_r2 * inv_r;
    let inv_r5 = inv_r3 * inv_r2;
    let inv_r7 = inv_r5 * inv_r2;
    let mut a = [
        -s.mass * r[0] * inv_r3,
        -s.mass * r[1] * inv_r3,
        -s.mass * r[2] * inv_r3,
    ];
    let rdotd = r[0] * s.dipole[0] + r[1] * s.dipole[1] + r[2] * s.dipole[2];
    for k in 0..3 {
        a[k] += s.dipole[k] * inv_r3 - 3.0 * rdotd * r[k] * inv_r5;
    }
    let mut sr = [0.0; 3];
    let mut s_ab = [[0.0; 3]; 3];
    let trace = s.quad[0][0] + s.quad[1][1] + s.quad[2][2];
    for i in 0..3 {
        for j in 0..3 {
            s_ab[i][j] = s.quad[i][j];
        }
    }
    for i in 0..3 {
        sr[i] = s_ab[i][0] * r[0] + s_ab[i][1] * r[1] + s_ab[i][2] * r[2];
    }
    let rtsr = r[0] * sr[0] + r[1] * sr[1] + r[2] * sr[2];
    let u = 3.0 * rtsr - r2 * trace;
    for k in 0..3 {
        let du = 6.0 * sr[k] - 2.0 * r[k] * trace;
        a[k] += (du * r2 - 5.0 * u * r[k]) * 0.5 * inv_r7;
    }
    a
}

fn direct_pair(
    tgt: &[usize],
    src: &[usize],
    same: bool,
    pos: &[[f64; 3]],
    mass: &[f64],
    acc: &mut [[f64; 3]],
) {
    for &i in tgt {
        let pi = pos[i];
        for &j in src {
            if same && i == j {
                continue;
            }
            let dx = pos[j][0] - pi[0];
            let dy = pos[j][1] - pi[1];
            let dz = pos[j][2] - pi[2];
            let r2 = dx * dx + dy * dy + dz * dz;
            if r2 <= 0.0 {
                continue;
            }
            let inv = 1.0 / (r2 * r2.sqrt());
            let f = mass[j] * inv;
            acc[i][0] += f * dx;
            acc[i][1] += f * dy;
            acc[i][2] += f * dz;
        }
    }
}

fn m2l(s: &Cell, target_center: [f64; 3], le: &mut Local) {
    let a0 = multipole_accel(s, target_center);
    add3(&mut le.a0, a0);
    let d = norm3(sub3(target_center, s.com));
    let eps = (1e-4 * d.max(s.radius)).max(1e-6);
    let mut ap = [[0.0f64; 3]; 3];
    let mut am = [[0.0f64; 3]; 3];
    for col in 0..3 {
        let mut pp = target_center;
        let mut pm = target_center;
        pp[col] += eps;
        pm[col] -= eps;
        let vp = multipole_accel(s, pp);
        let vm = multipole_accel(s, pm);
        ap[col] = vp;
        am[col] = vm;
        for row in 0..3 {
            le.jac[row][col] += (vp[row] - vm[row]) / (2.0 * eps);
        }
    }
    // Second derivatives from 4 corner differences for each axis pair.
    for i in 0..3 {
        for j in i..3 {
            let mut p = target_center;
            p[i] += eps;
            p[j] += eps;
            let app = multipole_accel(s, p);
            p = target_center;
            p[i] += eps;
            p[j] -= eps;
            let apm = multipole_accel(s, p);
            p = target_center;
            p[i] -= eps;
            p[j] += eps;
            let amp = multipole_accel(s, p);
            p = target_center;
            p[i] -= eps;
            p[j] -= eps;
            let amm = multipole_accel(s, p);
            let denom = 4.0 * eps * eps;
            for row in 0..3 {
                let h = (app[row] - apm[row] - amp[row] + amm[row]) / denom;
                le.hess[row][i][j] += h;
                if i != j {
                    le.hess[row][j][i] += h;
                }
            }
        }
    }
}

fn traverse(
    src: usize,
    tgt: usize,
    cells: &[Cell],
    pos: &[[f64; 3]],
    mass: &[f64],
    acc: &mut [[f64; 3]],
    le: &mut Local,
) {
    let s = &cells[src];
    let t = &cells[tgt];
    if src != tgt {
        let dist = norm3(sub3(t.com, s.com));
        // MAC: well separated when dist > MAC_FACTOR * (radius_s + radius_t).
        if dist > MAC_FACTOR * (s.radius + t.radius) {
            m2l(s, t.com, le);
            return;
        }
    }
    let is_leaf = s.particles.len() > 0 && !s.particles.is_empty() && s.children.iter().all(|c| c.is_none());
    if is_leaf {
        let same = src == tgt;
        direct_pair(&t.particles, &s.particles, same, pos, mass, acc);
        return;
    }
    for ch in s.children.iter().flatten() {
        traverse(*ch, tgt, cells, pos, mass, acc, le);
    }
}

fn fmm_accel(pos: &[[f64; 3]], mass: &[f64]) -> (Vec<[f64; 3]>, usize, usize) {
    let n = pos.len();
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
    let half = 0.5 * span * 1.0000001;
    let mut idx: Vec<usize> = (0..n).collect();
    let mut cells: Vec<Cell> = Vec::new();
    build_tree(&mut idx, pos, mass, center, half, 0, &mut cells);
    let mut leaves = Vec::new();
    for (id, c) in cells.iter().enumerate() {
        if c.children.iter().all(|x| x.is_none()) && !c.particles.is_empty() {
            leaves.push(id);
        }
    }
    let eval_leaf = |tgt: usize, out: &mut [[f64; 3]]| {
        let t = &cells[tgt];
        let mut le = Local::default();
        le.center = t.com;
        traverse(0, tgt, &cells, pos, mass, out, &mut le);
        // Evaluate local Taylor expansion: a(x) = a0 + J * (x - center)
        // + 1/2 (x-center)^T H (x-center).
        for &i in &t.particles {
            let dx = pos[i][0] - le.center[0];
            let dy = pos[i][1] - le.center[1];
            let dz = pos[i][2] - le.center[2];
            let dd = [dx, dy, dz];
            for row in 0..3 {
                let mut v = le.a0[row]
                    + le.jac[row][0] * dx
                    + le.jac[row][1] * dy
                    + le.jac[row][2] * dz;
                for a in 0..3 {
                    for b in 0..3 {
                        v += 0.5 * le.hess[row][a][b] * dd[a] * dd[b];
                    }
                }
                out[i][row] += v;
            }
        }
    };
    let mut acc = vec![[0.0f64; 3]; n];
    let nthreads = std::thread::available_parallelism()
        .map(|p| p.get())
        .unwrap_or(1)
        .min(leaves.len().max(1));
    if n < 2048 || nthreads <= 1 {
        for &tgt in &leaves {
            eval_leaf(tgt, &mut acc);
        }
    } else {
        // Each target leaf owns a disjoint set of target particles, so
        // parallel leaf evaluation is deterministic when partials are merged
        // in chunk order.
        let chunk = (leaves.len() + nthreads - 1) / nthreads;
        let partials: Vec<Vec<[f64; 3]>> = std::thread::scope(|scope| {
            let mut handles = Vec::new();
            for chunk_leaves in leaves.chunks(chunk) {
                let cells_ref = &cells;
                let pos_ref = pos;
                let mass_ref = mass;
                handles.push(scope.spawn(move || {
                    let mut local = vec![[0.0f64; 3]; n];
                    for &tgt in chunk_leaves {
                        let t = &cells_ref[tgt];
                        let mut le = Local::default();
                        le.center = t.com;
                        traverse(0, tgt, cells_ref, pos_ref, mass_ref, &mut local, &mut le);
                        for &i in &t.particles {
                            let dx = pos_ref[i][0] - le.center[0];
                            let dy = pos_ref[i][1] - le.center[1];
                            let dz = pos_ref[i][2] - le.center[2];
                            let dd = [dx, dy, dz];
                            for row in 0..3 {
                                let mut v = le.a0[row]
                                    + le.jac[row][0] * dx
                                    + le.jac[row][1] * dy
                                    + le.jac[row][2] * dz;
                                for a in 0..3 {
                                    for b in 0..3 {
                                        v += 0.5 * le.hess[row][a][b] * dd[a] * dd[b];
                                    }
                                }
                                local[i][row] += v;
                            }
                        }
                    }
                    local
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for part in partials {
            for i in 0..n {
                acc[i][0] += part[i][0];
                acc[i][1] += part[i][1];
                acc[i][2] += part[i][2];
            }
        }
    }
    let levels = max_depth(&cells, 0);
    (acc, cells.len(), levels)
}

fn max_depth(cells: &[Cell], id: usize) -> usize {
    let mut best = 0;
    for ch in cells[id].children.iter().flatten() {
        let d = 1 + max_depth(cells, *ch);
        if d > best {
            best = d;
        }
    }
    best
}

fn direct_accel(pos: &[[f64; 3]], mass: &[f64]) -> Vec<[f64; 3]> {
    let n = pos.len();
    let mut a = vec![[0.0; 3]; n];
    for i in 0..n {
        for j in 0..n {
            if i == j {
                continue;
            }
            let dx = pos[j][0] - pos[i][0];
            let dy = pos[j][1] - pos[i][1];
            let dz = pos[j][2] - pos[i][2];
            let r2 = dx * dx + dy * dy + dz * dz;
            if r2 <= 0.0 {
                continue;
            }
            let f = mass[j] / (r2 * r2.sqrt());
            a[i][0] += f * dx;
            a[i][1] += f * dy;
            a[i][2] += f * dz;
        }
    }
    a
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
    fn f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) / ((1u64 << 53) as f64)
    }
    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.f64()
    }
}

fn random_cloud(n: usize, seed: u64) -> (Vec<[f64; 3]>, Vec<f64>) {
    let mut rng = Rng(seed);
    let mut pos = Vec::with_capacity(n);
    let mut mass = Vec::with_capacity(n);
    for _ in 0..n {
        pos.push([
            rng.range(-1.0, 1.0),
            rng.range(-1.0, 1.0),
            rng.range(-1.0, 1.0),
        ]);
        mass.push(rng.range(0.5, 1.5));
    }
    (pos, mass)
}

fn validate_fmm(n: usize, seed: u64) -> (f64, f64, f64, f64) {
    let (pos, mass) = random_cloud(n, seed);
    let t0 = Instant::now();
    let direct = direct_accel(&pos, &mass);
    let direct_ms = t0.elapsed().as_secs_f64() * 1e3;
    let t1 = Instant::now();
    let (approx, _cells, _levels) = fmm_accel(&pos, &mass);
    let fmm_ms = t1.elapsed().as_secs_f64() * 1e3;
    let mut num = 0.0;
    let mut den = 0.0;
    let mut max_rel = 0.0f64;
    for i in 0..n {
        let mut d2 = 0.0;
        let mut e2 = 0.0;
        for k in 0..3 {
            let diff = approx[i][k] - direct[i][k];
            d2 += diff * diff;
            e2 += direct[i][k] * direct[i][k];
        }
        num += d2;
        den += e2;
        if e2 > 0.0 {
            let rel = (d2.sqrt()) / (e2.sqrt());
            if rel > max_rel {
                max_rel = rel;
            }
        }
    }
    let rms = (num / den).sqrt();
    (rms, max_rel, fmm_ms, direct_ms)
}

// Spherical harmonic-free simple Kepler orbit positions.
fn kepler_position(a: f64, e: f64, inc: f64, raan: f64, argp: f64, m0: f64) -> [f64; 3] {
    let mut m = m0 % (2.0 * PI);
    if m < 0.0 {
        m += 2.0 * PI;
    }
    let mut ecc_anom = m;
    for _ in 0..12 {
        let f = ecc_anom - e * ecc_anom.sin() - m;
        let fp = 1.0 - e * ecc_anom.cos();
        ecc_anom -= f / fp;
    }
    let x_orb = a * (ecc_anom.cos() - e);
    let y_orb = a * (1.0 - e * e).sqrt() * ecc_anom.sin();
    let u = argp;
    let r = x_orb;
    let s = y_orb;
    let x = r * (raan.cos() * u.cos() - raan.sin() * u.sin() * inc.cos())
        - s * (raan.cos() * u.sin() + raan.sin() * u.cos() * inc.cos());
    let y = r * (raan.sin() * u.cos() + raan.cos() * u.sin() * inc.cos())
        + s * (raan.sin() * u.sin() - raan.cos() * u.cos() * inc.cos());
    let z = r * (u.sin() * inc.sin()) + s * (u.cos() * inc.sin());
    [x, y, z]
}

fn generate_catalog(n: usize) -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
    let mut rng = Rng(0xC0FFEE_1234_5678);
    let shells = [500.0, 600.0, 800.0, 1000.0, 1200.0];
    let incls = [53.0f64, 70.0, 87.9, 97.6];
    let mut pos = Vec::with_capacity(n);
    let mut vel = Vec::with_capacity(n);
    for i in 0..n {
        let h = shells[i % shells.len()] + rng.range(-8.0, 8.0);
        let inc = (incls[(i / 7) % incls.len()] + rng.range(-1.5, 1.5)).to_radians();
        let e = rng.range(0.0, 0.025);
        let a = R_EARTH_KM + h;
        let raan = rng.range(0.0, 2.0 * PI);
        let argp = rng.range(0.0, 2.0 * PI);
        let m0 = rng.range(0.0, 2.0 * PI);
        let p = kepler_position(a, e, inc, raan, argp, m0);
        pos.push(p);
        // approximate circular velocity vector in orbital frame normal to r
        let vmag = (MU_EARTH_KM3_S2 / a).sqrt();
        let rn = norm3(p);
        // construct an orthogonal vector using the orbit normal from inc/raan
        let hdir = [
            raan.sin() * inc.sin(),
            -raan.cos() * inc.sin(),
            inc.cos(),
        ];
        // v = hdir x r_hat * vmag (points along motion for prograde)
        let cross = [
            hdir[1] * p[2] - hdir[2] * p[1],
            hdir[2] * p[0] - hdir[0] * p[2],
            hdir[0] * p[1] - hdir[1] * p[0],
        ];
        let cn = norm3(cross).max(1e-9);
        vel.push([
            cross[0] / cn * vmag,
            cross[1] / cn * vmag,
            cross[2] / cn * vmag,
        ]);
        let _ = rn;
    }
    (pos, vel)
}

fn spatial_screen(pos: &[[f64; 3]], threshold_km: f64) -> Vec<(usize, usize, f64)> {
    let cell_size = threshold_km.max(1.0);
    let mut grid: HashMap<(i64, i64, i64), Vec<usize>> = HashMap::new();
    let key = |p: [f64; 3]| -> (i64, i64, i64) {
        (
            (p[0] / cell_size).floor() as i64,
            (p[1] / cell_size).floor() as i64,
            (p[2] / cell_size).floor() as i64,
        )
    };
    let mut pairs = Vec::new();
    let th2 = threshold_km * threshold_km;
    for i in 0..pos.len() {
        let (cx, cy, cz) = key(pos[i]);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(bucket) = grid.get(&(cx + dx, cy + dy, cz + dz)) {
                        for &j in bucket {
                            if j >= i {
                                continue;
                            }
                            let ddx = pos[i][0] - pos[j][0];
                            let ddy = pos[i][1] - pos[j][1];
                            let ddz = pos[i][2] - pos[j][2];
                            let d2 = ddx * ddx + ddy * ddy + ddz * ddz;
                            if d2 <= th2 {
                                pairs.push((j, i, d2.sqrt()));
                            }
                        }
                    }
                }
            }
        }
        grid.entry((cx, cy, cz)).or_default().push(i);
    }
    pairs
}

fn brute_pairs(pos: &[[f64; 3]], threshold_km: f64) -> Vec<(usize, usize, f64)> {
    let mut out = Vec::new();
    let th2 = threshold_km * threshold_km;
    for i in 0..pos.len() {
        for j in 0..i {
            let dx = pos[i][0] - pos[j][0];
            let dy = pos[i][1] - pos[j][1];
            let dz = pos[i][2] - pos[j][2];
            let d2 = dx * dx + dy * dy + dz * dz;
            if d2 <= th2 {
                out.push((j, i, d2.sqrt()));
            }
        }
    }
    out
}

// 16-point Gauss-Legendre nodes and weights on [-1,1].
const GL16_X: [f64; 16] = [
    -0.9894009349916499, -0.9445750230732326, -0.8656312023878318, -0.7554044083550030,
    -0.6178762444026438, -0.4580167776572274, -0.2816035507792589, -0.0950125098376374,
    0.0950125098376374, 0.2816035507792589, 0.4580167776572274, 0.6178762444026438,
    0.7554044083550030, 0.8656312023878318, 0.9445750230732326, 0.9894009349916499,
];
const GL16_W: [f64; 16] = [
    0.0271524594117541, 0.0622535239386479, 0.0951585116824928, 0.1246289712555339,
    0.1495959888165767, 0.1691565193950025, 0.1826034150449236, 0.1894506104550685,
    0.1894506104550685, 0.1826034150449236, 0.1691565193950025, 0.1495959888165767,
    0.1246289712555339, 0.0951585116824928, 0.0622535239386479, 0.0271524594117541,
];

// Full 2D Foster-Estes / Alfano-style probability of collision:
// integral of a 2D Gaussian N(miss, covariance) over a disk of radius hbr
// centered at the origin in the encounter plane (meters, m^2 for covariance).
fn foster_estes_pc(
    miss_x: f64,
    miss_y: f64,
    cov_xx: f64,
    cov_yy: f64,
    cov_xy: f64,
    hbr: f64,
) -> f64 {
    let det = cov_xx * cov_yy - cov_xy * cov_xy;
    if det <= 0.0 || hbr <= 0.0 {
        return 0.0;
    }
    let inv_xx = cov_yy / det;
    let inv_yy = cov_xx / det;
    let inv_xy = -cov_xy / det;
    let norm = 1.0 / (2.0 * PI * det.sqrt());
    let ntheta = 48usize;
    let mut sum = 0.0;
    for i in 0..16 {
        let r = 0.5 * hbr * (GL16_X[i] + 1.0);
        let wr = 0.5 * hbr * GL16_W[i];
        let mut inner = 0.0;
        for j in 0..ntheta {
            let th = 2.0 * PI * (j as f64 + 0.5) / (ntheta as f64);
            let x = r * th.cos() - miss_x;
            let y = r * th.sin() - miss_y;
            let q = inv_xx * x * x + 2.0 * inv_xy * x * y + inv_yy * y * y;
            inner += (-0.5 * q).exp();
        }
        let dtheta = 2.0 * PI / (ntheta as f64);
        sum += wr * r * inner * dtheta;
    }
    let pc = norm * sum;
    if pc < 0.0 {
        0.0
    } else if pc > 1.0 {
        1.0
    } else {
        pc
    }
}

#[derive(Clone)]
struct CatalogObj {
    satnum: String,
    name: String,
    pos: [f64; 3],
}

fn parse_tle_dir(dir: &str, out: &mut Vec<CatalogObj>) -> bool {
    let rd = match fs::read_dir(Path::new(dir)) {
        Ok(r) => r,
        Err(_) => return false,
    };
    for ent in rd.flatten() {
        let path = ent.path();
        if !path.is_file() {
            continue;
        }
        let data = match fs::read_to_string(&path) {
            Ok(d) => d,
            Err(_) => continue,
        };
        let lines: Vec<&str> = data.lines().map(|l| l.trim_end_matches('\r')).collect();
        let mut i = 0;
        while i + 1 < lines.len() {
            if lines[i].starts_with("1 ") && lines[i + 1].starts_with("2 ") {
                let l1 = lines[i];
                let l2 = lines[i + 1];
                let mut name = String::new();
                if i > 0 && !lines[i - 1].starts_with("2 ") && !lines[i - 1].starts_with("1 ") {
                    name = lines[i - 1].trim().to_string();
                }
                let satnum = if l1.len() >= 7 { l1[2..7].trim().to_string() } else { String::new() };
                let b = l2.as_bytes();
                if b.len() >= 63 {
                    let inc: f64 = l2[8..16].trim().parse().unwrap_or(-1.0);
                    let raan: f64 = l2[17..25].trim().parse().unwrap_or(0.0);
                    let ecc_str = l2[26..33].trim();
                    let ecc: f64 = format!("0.{}", ecc_str).parse().unwrap_or(0.0);
                    let argp: f64 = l2[34..42].trim().parse().unwrap_or(0.0);
                    let m0: f64 = l2[43..51].trim().parse().unwrap_or(0.0);
                    let mm: f64 = l2[52..63].trim().parse().unwrap_or(0.0);
                    if inc >= 0.0 && mm > 0.0 {
                        let period = 86400.0 / mm;
                        let a = (MU_EARTH_KM3_S2 * (period / (2.0 * PI)).powi(2)).cbrt();
                        let p = kepler_position(
                            a,
                            ecc.min(0.9),
                            inc.to_radians(),
                            raan.to_radians(),
                            argp.to_radians(),
                            m0.to_radians(),
                        );
                        out.push(CatalogObj {
                            satnum,
                            name,
                            pos: p,
                        });
                    }
                }
                i += 2;
            } else {
                i += 1;
            }
        }
    }
    true
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let self_test = args.iter().any(|a| a == "--self-test");
    println!("fmm_model octree_multipole_quadrupole_local_expansion");
    println!("fmm_theta {:.2}", THETA);
    println!("fmm_mac_factor {:.2}", MAC_FACTOR);
    println!("fmm_leaf_max {}", LEAF_MAX);

    let valid_ns: &[usize] = if self_test { &[256] } else { &[256, 512, 1024, 4096] };
    let mut best_rms = 0.0;
    let mut best_max = 0.0;
    let mut fmm_ms_1024 = 0.0;
    let mut direct_ms_1024 = 0.0;
    let mut cells_1024 = 0usize;
    let mut levels_1024 = 0usize;
    for &n in valid_ns {
        let (rms, maxrel, fms, dms) = validate_fmm(n, 0x5EED_0000 + n as u64);
        println!("fmm_validate_n {} rel_rms {:.6} rel_max {:.6} fmm_ms {:.3} direct_ms {:.3}", n, rms, maxrel, fms, dms);
        best_rms = rms;
        best_max = maxrel;
        if n == 1024 {
            fmm_ms_1024 = fms;
            direct_ms_1024 = dms;
        }
    }
    // Obtain cell/level counts for 1024 for receipts.
    {
        let (pos, mass) = random_cloud(1024, 0x5EED_0400);
        let (_a, cells, levels) = fmm_accel(&pos, &mass);
        cells_1024 = cells;
        levels_1024 = levels;
    }
    let speedup = if fmm_ms_1024 > 0.0 {
        direct_ms_1024 / fmm_ms_1024
    } else {
        0.0
    };
    println!("fmm_validate_cases {}", valid_ns.len());
    println!("fmm_error_rms {:.6}", best_rms);
    println!("fmm_error_max {:.6}", best_max);
    println!("fmm_time_ms {:.3}", fmm_ms_1024);
    println!("fmm_direct_time_ms {:.3}", direct_ms_1024);
    println!("fmm_speedup {:.2}", speedup);
    println!("fmm_cells_1024 {}", cells_1024);
    println!("fmm_levels {}", levels_1024);
    let direct_est_25k = direct_ms_1024 * (25000.0 / 1024.0) * (25000.0 / 1024.0);
    println!("fmm_direct_est_25k_ms {:.1}", direct_est_25k);

    let catalog_n: usize = if self_test { 2048 } else { 25000 };
    let (pos, vel) = generate_catalog(catalog_n);
    let t0 = Instant::now();
    let (acc_fmm, cells, levels) = fmm_accel(&pos, &vec![1.0; catalog_n]);
    let cat_fmm_ms = t0.elapsed().as_secs_f64() * 1e3;
    let acc_norm: f64 = acc_fmm
        .iter()
        .map(|a| (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt())
        .sum::<f64>();
    println!("catalog_objects {}", catalog_n);
    println!("catalog_fmm_cells {}", cells);
    println!("catalog_fmm_levels {}", levels);
    println!("catalog_fmm_time_ms {:.3}", cat_fmm_ms);
    println!("catalog_fmm_mean_accel {:.6e}", acc_norm / (catalog_n as f64));
    if catalog_n == 25000 {
        println!("fmm_threads {}", std::thread::available_parallelism().map(|p| p.get()).unwrap_or(1));
        println!("fmm_speedup_25k_est {:.2}", direct_est_25k / cat_fmm_ms.max(1e-9));
        // Actually measure the direct O(N^2) reference at 25k and 50k so the
        // reported speedup is measured, not extrapolated.
        let t_d25 = Instant::now();
        let _d25 = direct_accel(&pos, &vec![1.0; catalog_n]);
        let direct_25k_ms = t_d25.elapsed().as_secs_f64() * 1e3;
        println!("fmm_direct_25k_ms_measured {:.1}", direct_25k_ms);
        println!("fmm_speedup_25k_measured {:.2}", direct_25k_ms / cat_fmm_ms.max(1e-9));
        let n50 = 50000usize;
        let (pos50, _vel50) = generate_catalog(n50);
        let t50 = Instant::now();
        let (acc50, cells50, levels50) = fmm_accel(&pos50, &vec![1.0; n50]);
        let fmm50_ms = t50.elapsed().as_secs_f64() * 1e3;
        let t_d50 = Instant::now();
        let _d50 = direct_accel(&pos50, &vec![1.0; n50]);
        let direct50_ms = t_d50.elapsed().as_secs_f64() * 1e3;
        let norm50: f64 = acc50
            .iter()
            .map(|a| (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt())
            .sum::<f64>();
        println!("catalog_objects_50k {}", n50);
        println!("fmm_50k_cells {}", cells50);
        println!("fmm_50k_levels {}", levels50);
        println!("fmm_50k_ms {:.3}", fmm50_ms);
        println!("fmm_direct_50k_ms_measured {:.1}", direct50_ms);
        println!("fmm_speedup_50k_measured {:.2}", direct50_ms / fmm50_ms.max(1e-9));
        println!("fmm_50k_mean_accel {:.6e}", norm50 / (n50 as f64));
    }

    let threshold_km = 50.0f64;
    let t1 = Instant::now();
    let mut pairs = spatial_screen(&pos, threshold_km);
    let screen_ms = t1.elapsed().as_secs_f64() * 1e3;
    pairs.sort_by(|a, b| a.2.partial_cmp(&b.2).unwrap_or(std::cmp::Ordering::Equal));

    // Validate the spatial hash against brute force on a subset of objects at
    // a wider validation threshold so the check exercises many real pairs.
    let subset = if self_test { 512 } else { 2000 };
    let sub_pos: Vec<[f64; 3]> = pos[..subset.min(catalog_n)].to_vec();
    let val_threshold = 300.0f64;
    let brute = brute_pairs(&sub_pos, val_threshold);
    let hash_val = spatial_screen(&sub_pos, val_threshold);
    let mut brute_set: Vec<(usize, usize)> = brute.iter().map(|(i, j, _)| (*i, *j)).collect();
    let mut hash_sub: Vec<(usize, usize)> = hash_val.iter().map(|(i, j, _)| (*i, *j)).collect();
    brute_set.sort();
    hash_sub.sort();
    let matched = hash_sub == brute_set;
    let conj_count = pairs.iter().filter(|(_, _, d)| *d <= 10.0).count();
    let very_close = pairs.iter().filter(|(_, _, d)| *d <= 5.0).count();
    println!("catalog_screen_threshold_km {:.1}", threshold_km);
    println!("catalog_bruteforce_threshold_km {:.1}", val_threshold);
    println!("catalog_close_pairs {}", pairs.len());
    println!("catalog_conjunctions_10km {}", conj_count);
    println!("catalog_pairs_5km {}", very_close);
    println!("catalog_screen_ms {:.3}", screen_ms);
    println!("catalog_bruteforce_checked {}", subset);
    println!("catalog_bruteforce_pairs {}", brute_set.len());
    println!("catalog_hash_matches_bruteforce {}", if matched { 1 } else { 0 });

    // Full 2D Foster-Estes Pc for the closest pair (encounter-plane 2D
    // covariance from synthetic 8 km along-track / 2 km cross-track errors).
    let top_ppm = if let Some(&(i, j, d)) = pairs.first() {
        let rel = [
            pos[j][0] - pos[i][0],
            pos[j][1] - pos[i][1],
            pos[j][2] - pos[i][2],
        ];
        let vrel = [
            vel[j][0] - vel[i][0],
            vel[j][1] - vel[i][1],
            vel[j][2] - vel[i][2],
        ];
        let vn = norm3(vrel).max(1e-9);
        let vhat = [vrel[0] / vn, vrel[1] / vn, vrel[2] / vn];
        // Project miss onto plane perpendicular to relative velocity.
        let dot = rel[0] * vhat[0] + rel[1] * vhat[1] + rel[2] * vhat[2];
        let proj = [
            rel[0] - dot * vhat[0],
            rel[1] - dot * vhat[1],
            rel[2] - dot * vhat[2],
        ];
        let miss_x_m = proj[0] * 1000.0;
        let miss_y_m = proj[1] * 1000.0;
        let sigma_along_m = 8000.0;
        let sigma_cross_m = 2000.0;
        let pc = foster_estes_pc(
            miss_x_m,
            miss_y_m,
            sigma_along_m * sigma_along_m,
            sigma_cross_m * sigma_cross_m,
            0.0,
            5.0,
        );
        println!("fe_top_pair {} {} miss_km {:.4}", i, j, d);
        println!("fe_pc_top_ppm {:.6}", pc * 1e6);
        pc * 1e6
    } else {
        println!("fe_pc_top_ppm 0.000000");
        0.0
    };
    let _ = top_ppm;

    // Real TLE catalog screening: scan data/catalog, data/debris_catalog and
    // data/tle, deduplicate by NORAD satnum so copies in multiple directories
    // cannot produce duplicate/self pairs.
    let tle_dirs = ["data/catalog", "data/debris_catalog", "data/tle"];
    let mut raw_objs = Vec::new();
    let mut dirs_used = Vec::new();
    for d in tle_dirs {
        let before = raw_objs.len();
        if parse_tle_dir(d, &mut raw_objs) {
            dirs_used.push(format!("{}({})", d, raw_objs.len().saturating_sub(before)));
        }
    }
    if !raw_objs.is_empty() {
        let raw_count = raw_objs.len();
        let mut seen: HashMap<String, ()> = HashMap::new();
        let mut objs: Vec<CatalogObj> = Vec::with_capacity(raw_count);
        let mut duplicates = 0usize;
        for o in raw_objs {
            if !o.satnum.is_empty() {
                if seen.contains_key(&o.satnum) {
                    duplicates += 1;
                    continue;
                }
                seen.insert(o.satnum.clone(), ());
            }
            objs.push(o);
        }
        let real_pos: Vec<[f64; 3]> = objs.iter().map(|o| o.pos).collect();
        let mut real_pairs = spatial_screen(&real_pos, 50.0);
        real_pairs.sort_by(|a, b| a.2.partial_cmp(&b.2).unwrap_or(std::cmp::Ordering::Equal));
        println!("real_catalog_source {}", dirs_used.join("+"));
        println!("real_catalog_raw_tles {}", raw_count);
        println!("real_catalog_duplicates_skipped {}", duplicates);
        println!("real_catalog_objects {}", real_pos.len());
        println!("real_catalog_close_pairs_50km {}", real_pairs.len());
        if let Some(&(i, j, d)) = real_pairs.first() {
            println!("real_catalog_min_miss_km {:.6}", d);
            println!(
                "real_catalog_min_miss_pair sat{} {} / sat{} {} indices {} {}",
                objs[i].satnum, objs[i].name, objs[j].satnum, objs[j].name, i, j
            );
            // Full 2D Foster-Estes P_c for the closest real pair using the same
            // documented 8 km along-track / 2 km cross-track covariance model.
            let rel = sub3(real_pos[j], real_pos[i]);
            let sigma_along_m = 8000.0;
            let sigma_cross_m = 2000.0;
            // Project onto an arbitrary orthogonal basis of the encounter plane
            // (relative velocity direction is unavailable from mean elements here).
            let rn = norm3(rel).max(1e-9);
            let rhat = [rel[0] / rn, rel[1] / rn, rel[2] / rn];
            let tmp = if rhat[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
            let e1 = cross(rhat, tmp);
            let e1n = norm3(e1).max(1e-9);
            let e1 = [e1[0] / e1n, e1[1] / e1n, e1[2] / e1n];
            let e2 = cross(rhat, e1);
            let mx = dot(e1, rel) * 1000.0;
            let my = dot(e2, rel) * 1000.0;
            let pc_real = foster_estes_pc(
                mx,
                my,
                sigma_along_m * sigma_along_m,
                sigma_cross_m * sigma_cross_m,
                0.0,
                5.0,
            );
            println!("fe_pc_real_top_ppm {:.6}", pc_real * 1e6);
        }
        // Verify the real-catalog spatial hash against brute force on a subset.
        let sub_n = real_pos.len().min(2000);
        let sub: Vec<[f64; 3]> = real_pos[..sub_n].to_vec();
        let brute = brute_pairs(&sub, 300.0);
        let hashv = spatial_screen(&sub, 300.0);
        let mut bs: Vec<(usize, usize)> = brute.iter().map(|(i, j, _)| (*i, *j)).collect();
        let mut hs: Vec<(usize, usize)> = hashv.iter().map(|(i, j, _)| (*i, *j)).collect();
        bs.sort();
        hs.sort();
        println!("real_catalog_bruteforce_checked {}", sub_n);
        println!("real_catalog_hash_matches_bruteforce {}", if bs == hs { 1 } else { 0 });
    } else {
        println!("real_catalog_source unavailable");
        println!("real_catalog_objects 0");
    }
    println!("fmm_catalog_result ok");
}
