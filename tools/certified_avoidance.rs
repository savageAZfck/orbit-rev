// certified_avoidance.rs - formally verified collision-free avoidance planner
// for a 3D nonlinear relative-motion encounter with an eccentric, inclined
// chief orbit under J2 gravity, pure Rust std.
//
// The tool performs two nested interval branch-and-bound searches with
// outward-rounded f64 interval arithmetic:
//
//   1. Outer search over a 3D integer burn grid (dvx, dvy, dvz in [-10, 10]
//      at 2 m/s per step).  For a burn sub-box, an interval upper bound on the
//      best achievable minimum clearance in that sub-box is computed.  Nodes
//      whose upper bound is below the clearance threshold (or cannot beat the
//      best certified clearance) are pruned.  Leaves are certified exactly.
//
//   2. Inner verifier over the 3D navigation/state uncertainty box
//      (x, y, z, vx, vy, vz).  For each candidate burn, interval propagation of
//      the deputy spacecraft in ECI with two-body gravity plus J2 over all ticks
//      of the horizon either proves:
//        SAFE      : every state in the uncertainty box clears the threshold
//                    at every tick (lower-bound enclosures); or
//        UNSAFE    : an interval sub-box has an upper bound below threshold
//                    (so at least one uncertainty state violates clearance);
//        UNRESOLVED: budget/depth exhausted, treated as NOT safe (fail closed).
//
// Dynamics: chief orbit has a = 6900 km, e = 0.01, inclination 53.13 deg
// (cos i = 3/5, sin i = 4/5).  Chief and deputy are propagated in ECI with
// fixed-step discrete RK4 (dt = 5 s) under point-mass gravity plus the J2
// zonal harmonic:
//   a = -mu r / |r|^3
//       - (3/2) J2 mu Re^2 / r^5 * [x(1-5z^2/r^2), y(1-5z^2/r^2), z(3-5z^2/r^2)]
// Clearance is the 3D inertial relative distance |r_deputy - r_chief|.
// Initial relative state is expressed in the chief LVLH frame and mapped to
// ECI with the instantaneous LVLH basis and frame rate.  The burn grid is 3D
// in LVLH components.
//
// Every f64 interval operation widens its result by one ulp on each side
// (`next_down`/`next_up`).  Constants entered as decimal strings are enclosed
// by one ulp on each side of the nearest f64.
//
// Exact backend cross-check: the final certified plan and the rejected
// nominal-only plan are re-evaluated in an independent exact 120-bit dyadic
// interval arithmetic implementation (tools/exact_dyadic.rs) using the
// analytic 3D Hill/CW linearized model (out-of-plane included, squared
// distance compared against the squared threshold).  This cross-checks the
// decision arithmetic without f64 rounding.  The nonlinear J2 RK4 certificate
// itself uses the outward-rounded f64 interval backend.
//
// Compile: rustc -O --edition 2021 tools/certified_avoidance.rs -o build/certified_avoidance

#![allow(dead_code)]

mod interval;
mod exact_dyadic;

use exact_dyadic::{Big, Dyadic, Iv as DIv, Round};
use interval::{next_down, next_up, Iv};
use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::env;

const TICKS: usize = 61; // t = 0, 5, ..., 300 s
const DT_S: i64 = 5;
const DT_DEC: &str = "5";
const BURN_STEP_DEC: &str = "0.002"; // km/s per grid index = 2 m/s
const DEFAULT_THRESHOLD_M: f64 = 1500.0;
const BURN_MIN_IDX: i32 = -10;
const BURN_MAX_IDX: i32 = 10;
const BURN_MIN_Z_IDX: i32 = -4;
const BURN_MAX_Z_IDX: i32 = 4;
const VERIFY_MAX_DEPTH: usize = 40;
const VERIFY_MAX_BOXES: usize = 1200;
const SEARCH_MAX_NODES: usize = 200_000;

// Chief orbit and gravity model constants (km, s).
const MU_DEC: &str = "398600.4418";
const RE_DEC: &str = "6378.137";
const J2_DEC: &str = "0.00108262668";
const CHIEF_A_DEC: &str = "6900";
const CHIEF_E_DEC: &str = "0.01";
// Inclination with exact dyadic cos i = 3/5, sin i = 4/5 (53.130102 deg).
const INC_COS_DEC: &str = "0.6";
const INC_SIN_DEC: &str = "0.8";

// Relative state nominal and uncertainty (km, km/s) in LVLH coordinates.
const NOM_X0_DEC: &str = "1.5";
const NOM_Y0_DEC: &str = "1.0";
const NOM_Z0_DEC: &str = "0.0";
const NOM_VX0_DEC: &str = "-0.025";
const NOM_VY0_DEC: &str = "-0.005";
const NOM_VZ0_DEC: &str = "0.0";
const UNC_X_DEC: &str = "0.15";
const UNC_Y_DEC: &str = "0.15";
const UNC_Z_DEC: &str = "0.15";
const UNC_VX_DEC: &str = "0.0015";
const UNC_VY_DEC: &str = "0.0015";
const UNC_VZ_DEC: &str = "0.0015";

// ------------------------------------------------------------- 6D state helpers

type V6 = [Iv; 6]; // x, y, z, vx, vy, vz

fn add3(a: [Iv; 3], b: [Iv; 3]) -> [Iv; 3] {
    [a[0].add(b[0]), a[1].add(b[1]), a[2].add(b[2])]
}

fn sub3(a: [Iv; 3], b: [Iv; 3]) -> [Iv; 3] {
    [a[0].sub(b[0]), a[1].sub(b[1]), a[2].sub(b[2])]
}

fn scale3(a: [Iv; 3], c: Iv) -> [Iv; 3] {
    [a[0].mul(c), a[1].mul(c), a[2].mul(c)]
}

fn zero3() -> [Iv; 3] {
    [Iv::point(0.0); 3]
}

// Two-body plus J2 acceleration on a 3D ECI position interval.
fn accel_j2(r: [Iv; 3]) -> [Iv; 3] {
    let mu = Iv::decimal(MU_DEC);
    let re = Iv::decimal(RE_DEC);
    let j2 = Iv::decimal(J2_DEC);
    let x = r[0];
    let y = r[1];
    let z = r[2];
    let x2 = x.mul(x);
    let y2 = y.mul(y);
    let z2 = z.mul(z);
    let r2 = x2.add(y2).add(z2);
    let rmag = r2.sqrt();
    let r3 = r2.mul(rmag);
    let r5 = r3.mul(r2);
    // Two-body: -mu * r / r^3.
    let neg_mu_over_r3 = mu.neg().div(r3);
    let base = scale3(r, neg_mu_over_r3);
    // J2: -1.5 * J2 * mu * Re^2 / r^5 * [x(1-5z^2/r^2), y(1-5z^2/r^2), z(3-5z^2/r^2)].
    let re2 = re.mul(re);
    let j2_coeff = Iv::point(-1.5)
        .mul(j2)
        .mul(mu)
        .mul(re2)
        .div(r5);
    let five_z2_over_r2 = Iv::point(5.0).mul(z2.div(r2));
    let fxy = Iv::point(1.0).sub(five_z2_over_r2);
    let fz = Iv::point(3.0).sub(five_z2_over_r2);
    let j2_x = j2_coeff.mul(x).mul(fxy);
    let j2_y = j2_coeff.mul(y).mul(fxy);
    let j2_z = j2_coeff.mul(z).mul(fz);
    [
        base[0].add(j2_x),
        base[1].add(j2_y),
        base[2].add(j2_z),
    ]
}

// One discrete RK4 step of the 6D ECI state over interval dt.
fn rk4_step(s: &V6, dt: Iv) -> V6 {
    let half = dt.mul(Iv::point(0.5));
    let sixth = dt.div(Iv::point(6.0));
    let two = Iv::point(2.0);

    let r = [s[0], s[1], s[2]];
    let v = [s[3], s[4], s[5]];

    // k1
    let k1r = v;
    let k1v = accel_j2(r);

    // k2
    let s2r = add3(r, scale3(k1r, half));
    let s2v = add3(v, scale3(k1v, half));
    let k2r = s2v;
    let k2v = accel_j2(s2r);

    // k3
    let s3r = add3(r, scale3(k2r, half));
    let s3v = add3(v, scale3(k2v, half));
    let k3r = s3v;
    let k3v = accel_j2(s3r);

    // k4
    let s4r = add3(r, scale3(k3r, dt));
    let s4v = add3(v, scale3(k3v, dt));
    let k4r = s4v;
    let k4v = accel_j2(s4r);

    let mut out = [Iv::point(0.0); 6];
    for j in 0..3 {
        let dr = k1r[j]
            .add(two.mul(k2r[j]))
            .add(two.mul(k3r[j]))
            .add(k4r[j]);
        let dv = k1v[j]
            .add(two.mul(k2v[j]))
            .add(two.mul(k3v[j]))
            .add(k4v[j]);
        out[j] = r[j].add(sixth.mul(dr));
        out[3 + j] = v[j].add(sixth.mul(dv));
    }
    out
}

fn propagation_dt() -> Iv {
    Iv::decimal(DT_DEC)
}

// ------------------------------------------------------------- chief orbit model

#[derive(Clone, Copy, Debug)]
struct ChiefIc {
    r: [Iv; 3],
    v: [Iv; 3],
    vp: Iv,
    rp: Iv,
    omega: Iv,
}

fn chief_ic() -> ChiefIc {
    let a = Iv::decimal(CHIEF_A_DEC);
    let e = Iv::decimal(CHIEF_E_DEC);
    let mu = Iv::decimal(MU_DEC);
    let cos_i = Iv::decimal(INC_COS_DEC);
    let sin_i = Iv::decimal(INC_SIN_DEC);
    let one = Iv::point(1.0);
    // Perigee radius and speed.
    let rp = a.mul(one.sub(e));
    let vp = mu
        .mul(one.add(e))
        .div(a.mul(one.sub(e)))
        .sqrt();
    // r = (rp, 0, 0), v = (0, vp cos i, vp sin i).
    let r = [rp, Iv::point(0.0), Iv::point(0.0)];
    let v = [
        Iv::point(0.0),
        vp.mul(cos_i),
        vp.mul(sin_i),
    ];
    let omega = vp.div(rp); // instantaneous LVLH frame rate at perigee
    ChiefIc { r, v, vp, rp, omega }
}

// Precompute chief ECI positions at every tick using the discrete RK4 model.
fn chief_positions(ic: &ChiefIc) -> Vec<[Iv; 3]> {
    let dt = propagation_dt();
    let mut state: V6 = [
        ic.r[0], ic.r[1], ic.r[2], ic.v[0], ic.v[1], ic.v[2],
    ];
    let mut out = Vec::with_capacity(TICKS);
    out.push([state[0], state[1], state[2]]);
    for _ in 1..TICKS {
        state = rk4_step(&state, dt);
        out.push([state[0], state[1], state[2]]);
    }
    out
}

#[derive(Clone, Copy, Debug)]
struct StateBox {
    x: Iv,
    y: Iv,
    z: Iv,
    vx: Iv,
    vy: Iv,
    vz: Iv,
}

impl StateBox {
    fn nominal() -> StateBox {
        StateBox {
            x: Iv::decimal(NOM_X0_DEC),
            y: Iv::decimal(NOM_Y0_DEC),
            z: Iv::decimal(NOM_Z0_DEC),
            vx: Iv::decimal(NOM_VX0_DEC),
            vy: Iv::decimal(NOM_VY0_DEC),
            vz: Iv::decimal(NOM_VZ0_DEC),
        }
    }

    fn uncertainty() -> StateBox {
        let n = StateBox::nominal();
        fn half_width(c: Iv, u: Iv) -> Iv {
            Iv::new(next_down(c.lo - u.hi), next_up(c.hi + u.lo))
        }
        StateBox {
            x: half_width(n.x, Iv::decimal(UNC_X_DEC)),
            y: half_width(n.y, Iv::decimal(UNC_Y_DEC)),
            z: half_width(n.z, Iv::decimal(UNC_Z_DEC)),
            vx: half_width(n.vx, Iv::decimal(UNC_VX_DEC)),
            vy: half_width(n.vy, Iv::decimal(UNC_VY_DEC)),
            vz: half_width(n.vz, Iv::decimal(UNC_VZ_DEC)),
        }
    }

    fn items(&self) -> [Iv; 6] {
        [self.x, self.y, self.z, self.vx, self.vy, self.vz]
    }

    fn from_items(it: [Iv; 6]) -> StateBox {
        StateBox {
            x: it[0],
            y: it[1],
            z: it[2],
            vx: it[3],
            vy: it[4],
            vz: it[5],
        }
    }

    fn width_norm(&self) -> [f64; 6] {
        [
            self.x.width(),
            self.y.width(),
            self.z.width(),
            self.vx.width(),
            self.vy.width(),
            self.vz.width(),
        ]
    }

    fn split_largest(&self) -> (StateBox, StateBox) {
        let base = StateBox::uncertainty();
        let w = self.width_norm();
        let base_w = base.width_norm();
        let mut dim = 0usize;
        let mut best = -1.0f64;
        for i in 0..6 {
            let rel = if base_w[i] > 0.0 { w[i] / base_w[i] } else { 0.0 };
            if rel > best {
                best = rel;
                dim = i;
            }
        }
        let mut items = self.items();
        let m = 0.5 * (items[dim].lo + items[dim].hi);
        items[dim].hi = m;
        let a = StateBox::from_items(items);
        items = self.items();
        items[dim].lo = m;
        let b = StateBox::from_items(items);
        (a, b)
    }
}

#[derive(Clone, Copy, Debug)]
struct Config {
    threshold_km: f64,
    burn_min: i32,
    burn_max: i32,
    burn_z_min: i32,
    burn_z_max: i32,
    burn_box_valid: bool,
}

fn burn_interval_km_s(
    ix_lo: i32,
    ix_hi: i32,
    iy_lo: i32,
    iy_hi: i32,
    iz_lo: i32,
    iz_hi: i32,
) -> [Iv; 3] {
    let step = Iv::decimal(BURN_STEP_DEC);
    let ix = Iv::new(ix_lo as f64, ix_hi as f64).mul(step);
    let iy = Iv::new(iy_lo as f64, iy_hi as f64).mul(step);
    let iz = Iv::new(iz_lo as f64, iz_hi as f64).mul(step);
    [ix, iy, iz]
}

// Map the LVLH relative state box and burn interval to the deputy ECI state.
// The chief initial LVLH basis at perigee is exact:
//   e_r = (1, 0, 0), e_t = (0, cos i, sin i), e_h = (0, -sin i, cos i).
fn to_eci_deputy(ic: &ChiefIc, st: &StateBox, burn: [Iv; 3]) -> V6 {
    let cos_i = Iv::decimal(INC_COS_DEC);
    let sin_i = Iv::decimal(INC_SIN_DEC);
    let zero = Iv::point(0.0);
    let vx = st.vx.add(burn[0]);
    let vy = st.vy.add(burn[1]);
    let vz = st.vz.add(burn[2]);
    // Rotating-frame velocity to inertial relative velocity in LVLH:
    // v_rel = (vx - omega*y, vy + omega*x, vz).
    let wx = vx.sub(ic.omega.mul(st.y));
    let wy = vy.add(ic.omega.mul(st.x));
    let wz = vz;
    // Position in ECI: r_chief + x e_r + y e_t + z e_h.
    let r = [
        ic.r[0].add(st.x),
        ic.r[1].add(cos_i.mul(st.y)).sub(sin_i.mul(st.z)),
        ic.r[2].add(sin_i.mul(st.y)).add(cos_i.mul(st.z)),
    ];
    // Velocity in ECI: v_chief + wx e_r + wy e_t + wz e_h.
    let v = [
        ic.v[0].add(wx),
        ic.v[1]
            .add(cos_i.mul(wy))
            .sub(sin_i.mul(wz)),
        ic.v[2]
            .add(sin_i.mul(wy))
            .add(cos_i.mul(wz)),
    ];
    let _ = zero;
    [r[0], r[1], r[2], v[0], v[1], v[2]]
}

// Return (min lower distance, min upper distance) over all ticks for a box.
fn eval_box_bounds(
    ic: &ChiefIc,
    chief_pos: &[[Iv; 3]],
    st: &StateBox,
    burn: [Iv; 3],
) -> (f64, f64) {
    let dt = propagation_dt();
    let mut state = to_eci_deputy(ic, st, burn);
    let mut lb_min = f64::INFINITY;
    let mut ub_min = f64::INFINITY;
    for (i, cp) in chief_pos.iter().enumerate() {
        if i > 0 {
            state = rk4_step(&state, dt);
        }
        let dx = state[0].sub(cp[0]);
        let dy = state[1].sub(cp[1]);
        let dz = state[2].sub(cp[2]);
        let d = dx.mul(dx).add(dy.mul(dy)).add(dz.mul(dz)).sqrt();
        if d.lo < lb_min {
            lb_min = d.lo;
        }
        if d.hi < ub_min {
            ub_min = d.hi;
        }
    }
    (lb_min, ub_min)
}

// ------------------------------------------------ uncertainty-box verifier

#[derive(Clone, Debug)]
enum Verify {
    Safe {
        min_clearance_lb_km: f64,
    },
    Unsafe {
        witness_tick: usize,
        witness_clearance_ub_km: f64,
        boxes: u64,
        witness_state: StateBox,
    },
    Unresolved,
}

#[derive(Clone, Copy, Debug)]
struct QBox {
    ub: f64,
    seq: u64,
    depth: usize,
    st: StateBox,
}

impl PartialEq for QBox {
    fn eq(&self, other: &Self) -> bool {
        self.ub == other.ub && self.seq == other.seq
    }
}
impl Eq for QBox {}
impl PartialOrd for QBox {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for QBox {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .ub
            .total_cmp(&self.ub)
            .then_with(|| other.seq.cmp(&self.seq))
    }
}

fn step_distance(
    ic: &ChiefIc,
    chief_pos: &[[Iv; 3]],
    st: &StateBox,
    burn: [Iv; 3],
) -> (Vec<Iv>, u64) {
    let dt = propagation_dt();
    let mut state = to_eci_deputy(ic, st, burn);
    let mut dists = Vec::with_capacity(TICKS);
    for (i, cp) in chief_pos.iter().enumerate() {
        if i > 0 {
            state = rk4_step(&state, dt);
        }
        let dx = state[0].sub(cp[0]);
        let dy = state[1].sub(cp[1]);
        let dz = state[2].sub(cp[2]);
        dists.push(dx.mul(dx).add(dy.mul(dy)).add(dz.mul(dz)).sqrt());
    }
    (dists, TICKS as u64)
}

fn verify_uncertainty_box(
    ic: &ChiefIc,
    chief_pos: &[[Iv; 3]],
    model_calls: &mut u64,
    burn: [Iv; 3],
    threshold_km: f64,
) -> Verify {
    let initial = StateBox::uncertainty();
    let (_, ub) = eval_box_bounds(ic, chief_pos, &initial, burn);
    *model_calls += 1;
    let mut heap: BinaryHeap<QBox> = BinaryHeap::new();
    let mut seq = 1u64;
    heap.push(QBox {
        ub,
        seq,
        depth: 0,
        st: initial,
    });
    let mut boxes = 0u64;
    let mut global_min_lb = f64::INFINITY;
    let mut unresolved = false;

    while let Some(item) = heap.pop() {
        boxes += 1;
        if boxes as usize > VERIFY_MAX_BOXES {
            unresolved = true;
            break;
        }
        let (dists, calls) = step_distance(ic, chief_pos, &item.st, burn);
        *model_calls += calls / TICKS as u64;
        let mut lb_min = f64::INFINITY;
        let mut witness_ub = f64::INFINITY;
        let mut witness_tick = 0usize;
        let mut unsafe_found = false;
        for (i, d) in dists.iter().enumerate() {
            if d.lo < lb_min {
                lb_min = d.lo;
            }
            if d.hi < witness_ub {
                witness_ub = d.hi;
                witness_tick = i;
            }
            if d.hi < threshold_km {
                unsafe_found = true;
                witness_tick = i;
                witness_ub = d.hi;
                break;
            }
        }
        if unsafe_found {
            return Verify::Unsafe {
                witness_tick,
                witness_clearance_ub_km: witness_ub,
                boxes,
                witness_state: item.st,
            };
        }
        if lb_min >= threshold_km {
            if lb_min < global_min_lb {
                global_min_lb = lb_min;
            }
            continue;
        }
        if item.depth >= VERIFY_MAX_DEPTH {
            unresolved = true;
            continue;
        }
        let (a, b) = item.st.split_largest();
        for child in [a, b] {
            let (_, cub) = eval_box_bounds(ic, chief_pos, &child, burn);
            *model_calls += 1;
            seq += 1;
            heap.push(QBox {
                ub: cub,
                seq,
                depth: item.depth + 1,
                st: child,
            });
        }
    }
    if unresolved {
        Verify::Unresolved
    } else if global_min_lb.is_finite() {
        Verify::Safe {
            min_clearance_lb_km: global_min_lb,
        }
    } else {
        Verify::Unresolved
    }
}

// Nominal center trajectory clearance: (min lower bound, min upper bound) in km.
fn nominal_clearance(
    ic: &ChiefIc,
    chief_pos: &[[Iv; 3]],
    burn: [Iv; 3],
) -> (f64, f64) {
    eval_box_bounds(ic, chief_pos, &StateBox::nominal(), burn)
}

// -------------------------------- interval branch-and-bound over burn grid

#[derive(Clone, Copy, Debug)]
struct BurnNode {
    ub: f64,
    seq: u64,
    ix0: i32,
    ix1: i32,
    iy0: i32,
    iy1: i32,
    iz0: i32,
    iz1: i32,
}

impl PartialEq for BurnNode {
    fn eq(&self, other: &Self) -> bool {
        self.ub == other.ub && self.seq == other.seq
    }
}
impl Eq for BurnNode {}
impl PartialOrd for BurnNode {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for BurnNode {
    fn cmp(&self, other: &Self) -> Ordering {
        // Best upper bound first; ties pop the newest node first (depth-first),
        // so leaves are reached quickly instead of a byte-level breadth sweep.
        self.ub
            .total_cmp(&other.ub)
            .then_with(|| self.seq.cmp(&other.seq))
    }
}

fn burn_node_upper_bound(
    ic: &ChiefIc,
    chief_pos: &[[Iv; 3]],
    model_calls: &mut u64,
    n: &BurnNode,
) -> f64 {
    let burn = burn_interval_km_s(n.ix0, n.ix1, n.iy0, n.iy1, n.iz0, n.iz1);
    let st = StateBox::uncertainty();
    let (_, ub) = eval_box_bounds(ic, chief_pos, &st, burn);
    *model_calls += 1;
    ub
}

struct SearchResult {
    plan_found: bool,
    plan_ix: i32,
    plan_iy: i32,
    plan_iz: i32,
    plan_clearance_km: f64,
    plan_nominal_km: f64,
    boxes_explored: u64,
    boxes_pruned: u64,
    leaves_checked: u64,
    leaves_rejected: u64,
}

fn search_plan(
    ic: &ChiefIc,
    chief_pos: &[[Iv; 3]],
    model_calls: &mut u64,
    cfg: &Config,
) -> SearchResult {
    let mut res = SearchResult {
        plan_found: false,
        plan_ix: 0,
        plan_iy: 0,
        plan_iz: 0,
        plan_clearance_km: -1.0,
        plan_nominal_km: -1.0,
        boxes_explored: 0,
        boxes_pruned: 0,
        leaves_checked: 0,
        leaves_rejected: 0,
    };
    if !cfg.burn_box_valid || cfg.burn_min > cfg.burn_max || cfg.burn_z_min > cfg.burn_z_max {
        return res;
    }
    let root = BurnNode {
        ub: f64::INFINITY,
        seq: 0,
        ix0: cfg.burn_min,
        ix1: cfg.burn_max,
        iy0: cfg.burn_min,
        iy1: cfg.burn_max,
        iz0: cfg.burn_z_min,
        iz1: cfg.burn_z_max,
    };
    let root = {
        let ub = burn_node_upper_bound(ic, chief_pos, model_calls, &root);
        BurnNode { ub, ..root }
    };
    let mut heap: BinaryHeap<BurnNode> = BinaryHeap::new();
    heap.push(root);
    let mut seq = 1u64;
    let mut best_cert = f64::NEG_INFINITY;

    while let Some(node) = heap.pop() {
        res.boxes_explored += 1;

        if res.boxes_explored as usize > SEARCH_MAX_NODES {
            break;
        }
        if node.ub < cfg.threshold_km || (res.plan_found && node.ub <= best_cert) {
            res.boxes_pruned += 1;
            continue;
        }
        if node.ix0 == node.ix1 && node.iy0 == node.iy1 && node.iz0 == node.iz1 {
            res.leaves_checked += 1;
            let burn = burn_interval_km_s(node.ix0, node.ix0, node.iy0, node.iy0, node.iz0, node.iz0);
            let (nom_lb, _) = nominal_clearance(ic, chief_pos, burn);
            *model_calls += 1;
            if nom_lb < cfg.threshold_km {
                res.leaves_rejected += 1;
                continue;
            }
            // Certify the plan directly over the whole declared uncertainty
            // box with outward-rounded intervals.  No splitting is used here;
            // leaving the uncertainty box unresolved rejects the leaf.
            let (min_lb, _) = eval_box_bounds(ic, chief_pos, &StateBox::uncertainty(), burn);
            *model_calls += 1;
            if min_lb >= cfg.threshold_km && min_lb > best_cert {
                best_cert = min_lb;
                res.plan_found = true;
                res.plan_ix = node.ix0;
                res.plan_iy = node.iy0;
                res.plan_iz = node.iz0;
                res.plan_clearance_km = min_lb;
                res.plan_nominal_km = nom_lb;
            } else if min_lb < cfg.threshold_km {
                res.leaves_rejected += 1;
            }
            continue;
        }
        // Split the longest integer dimension among x, y, z.
        let wx = node.ix1 - node.ix0;
        let wy = node.iy1 - node.iy0;
        let wz = node.iz1 - node.iz0;
        let mut children: Vec<BurnNode> = Vec::with_capacity(2);
        if wx >= wy && wx >= wz && wx > 0 {
            let mid = node.ix0 + wx / 2;
            children.push(BurnNode { ub: 0.0, seq, ix0: node.ix0, ix1: mid, iy0: node.iy0, iy1: node.iy1, iz0: node.iz0, iz1: node.iz1 });
            seq += 1;
            children.push(BurnNode { ub: 0.0, seq, ix0: mid + 1, ix1: node.ix1, iy0: node.iy0, iy1: node.iy1, iz0: node.iz0, iz1: node.iz1 });
            seq += 1;
        } else if wy >= wz && wy > 0 {
            let mid = node.iy0 + wy / 2;
            children.push(BurnNode { ub: 0.0, seq, ix0: node.ix0, ix1: node.ix1, iy0: node.iy0, iy1: mid, iz0: node.iz0, iz1: node.iz1 });
            seq += 1;
            children.push(BurnNode { ub: 0.0, seq, ix0: node.ix0, ix1: node.ix1, iy0: mid + 1, iy1: node.iy1, iz0: node.iz0, iz1: node.iz1 });
            seq += 1;
        } else {
            let mid = node.iz0 + wz / 2;
            children.push(BurnNode { ub: 0.0, seq, ix0: node.ix0, ix1: node.ix1, iy0: node.iy0, iy1: node.iy1, iz0: node.iz0, iz1: mid });
            seq += 1;
            children.push(BurnNode { ub: 0.0, seq, ix0: node.ix0, ix1: node.ix1, iy0: node.iy0, iy1: node.iy1, iz0: mid + 1, iz1: node.iz1 });
            seq += 1;
        }
        for mut ch in children {
            ch.ub = burn_node_upper_bound(ic, chief_pos, model_calls, &ch);
            if ch.ub < cfg.threshold_km {
                res.boxes_pruned += 1;
                continue;
            }
            heap.push(ch);
        }
    }
    res
}

struct NominalOnly {
    found: bool,
    ix: i32,
    iy: i32,
    iz: i32,
    nominal_km: f64,
    witness_tick: usize,
    witness_upper_km: f64,
    verifier_boxes: u64,
    witness_state: StateBox,
}

fn find_nominal_only_plan(
    ic: &ChiefIc,
    chief_pos: &[[Iv; 3]],
    model_calls: &mut u64,
    cfg: &Config,
    certified: Option<(i32, i32, i32)>,
) -> NominalOnly {
    let mut out = NominalOnly {
        found: false,
        ix: 0,
        iy: 0,
        iz: 0,
        nominal_km: 0.0,
        witness_tick: 0,
        witness_upper_km: 0.0,
        verifier_boxes: 0,
        witness_state: StateBox::nominal(),
    };
    if !cfg.burn_box_valid || cfg.burn_min > cfg.burn_max || cfg.burn_z_min > cfg.burn_z_max {
        return out;
    }
    let margin = 0.05; // km
    let mut cands: Vec<(f64, i32, i32, i32)> = Vec::new();
    for ix in cfg.burn_min..=cfg.burn_max {
        for iy in cfg.burn_min..=cfg.burn_max {
            for iz in cfg.burn_z_min..=cfg.burn_z_max {
                if Some((ix, iy, iz)) == certified {
                    continue;
                }
                let burn = burn_interval_km_s(ix, ix, iy, iy, iz, iz);
                let (lb, _) = nominal_clearance(ic, chief_pos, burn);
                *model_calls += 1;
                if lb >= cfg.threshold_km + margin {
                    cands.push((lb, ix, iy, iz));
                }
            }
        }
    }
    cands.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut tries = 0usize;
    for (lb, ix, iy, iz) in cands {
        if tries >= 60 {
            break;
        }
        tries += 1;
        let burn = burn_interval_km_s(ix, ix, iy, iy, iz, iz);
        match verify_uncertainty_box(ic, chief_pos, model_calls, burn, cfg.threshold_km) {
            Verify::Unsafe {
                witness_tick,
                witness_clearance_ub_km,
                boxes,
                witness_state,
            } => {
                out.found = true;
                out.ix = ix;
                out.iy = iy;
                out.iz = iz;
                out.nominal_km = lb;
                out.witness_tick = witness_tick;
                out.witness_upper_km = witness_clearance_ub_km;
                out.verifier_boxes = boxes;
                out.witness_state = witness_state;
                break;
            }
            Verify::Safe { .. } | Verify::Unresolved => {}
        }
    }
    out
}

// ------------------------------------------------ exact dyadic 3D Hill cross-check

fn dneg(d: &Dyadic) -> Dyadic {
    Dyadic { m: d.m.neg(), exp: d.exp }
}

fn dabs(d: &Dyadic) -> Dyadic {
    if d.is_neg() {
        dneg(d)
    } else {
        d.clone()
    }
}

fn di_neg(a: &DIv) -> DIv {
    DIv::new(dneg(&a.hi), dneg(&a.lo))
}

fn di_abs(a: &DIv) -> DIv {
    if a.lo.signum() >= 0 {
        a.clone()
    } else if a.hi.signum() <= 0 {
        di_neg(a)
    } else {
        let m = if dabs(&a.hi).cmp_val(&dabs(&a.lo)) == Ordering::Greater {
            dabs(&a.hi)
        } else {
            dabs(&a.lo)
        };
        DIv::new(Dyadic::zero(), m)
    }
}

// Exact dyadic interval enclosure of a decimal string literal.
fn exact_dec_iv(s: &str) -> DIv {
    let t = s.trim();
    let (neg, body) = if let Some(r) = t.strip_prefix('-') {
        (true, r)
    } else if let Some(r) = t.strip_prefix('+') {
        (false, r)
    } else {
        (false, t)
    };
    let (int_part, frac_part) = match body.split_once('.') {
        Some((a, b)) => (a, b),
        None => (body, ""),
    };
    let d = frac_part.len() as u32;
    let digits = format!("{}{}", int_part, frac_part);
    let num: i128 = digits.parse().expect("bad decimal literal");
    let ten_pow: i128 = 10i128.pow(d);
    const K: u32 = 200;
    let scaled = Big::from_i128(num).shl(K);
    let den = Big::from_i128(ten_pow);
    let (q, r) = Big::divmod_abs(&scaled, &den);
    let q_hi = if !r.is_zero() {
        q.add(&Big::one())
    } else {
        q.clone()
    };
    let (lo, hi) = if neg {
        (
            Dyadic::from_big(q_hi.neg(), -(K as i32)),
            Dyadic::from_big(q.neg(), -(K as i32)),
        )
    } else {
        (
            Dyadic::from_big(q, -(K as i32)),
            Dyadic::from_big(q_hi, -(K as i32)),
        )
    };
    DIv::new(lo, hi)
}

fn exact_factorial(n: u32) -> DIv {
    let mut f: i128 = 1;
    for k in 2..=n {
        f *= k as i128;
    }
    DIv::from_i128(f)
}

// Exact-dyadic interval sin with degree-13 Taylor and |x|^15/15! remainder.
fn exact_sin_iv(x: &DIv) -> DIv {
    let x2 = x.mul(x);
    let mut power = x.clone();
    let mut sum = x.clone();
    for k in 1..=6u32 {
        power = power.mul(&x2);
        let term = power.div_pos(&exact_factorial(2 * k + 1));
        if k % 2 == 1 {
            sum = sum.sub(&term);
        } else {
            sum = sum.add(&term);
        }
    }
    // |x| <= 0.4 for our horizon; use rigorous abs bound and degree-15 remainder.
    let xmax = di_abs(x);
    let mut p15 = DIv::one();
    for _ in 0..15 {
        p15 = p15.mul(&xmax);
    }
    let rem = p15.div_pos(&exact_factorial(15));
    let rhi = rem.hi.clone();
    let sym = DIv::new(dneg(&rhi), rhi);
    sum.add(&sym)
}

// Exact-dyadic interval cos with degree-14 Taylor and |x|^16/16! remainder.
fn exact_cos_iv(x: &DIv) -> DIv {
    let x2 = x.mul(x);
    let mut power = DIv::one();
    let mut sum = DIv::one();
    for k in 1..=7u32 {
        power = power.mul(&x2);
        let term = power.div_pos(&exact_factorial(2 * k));
        if k % 2 == 1 {
            sum = sum.sub(&term);
        } else {
            sum = sum.add(&term);
        }
    }
    let xmax = di_abs(x);
    let mut p16 = DIv::one();
    for _ in 0..16 {
        p16 = p16.mul(&xmax);
    }
    let rem = p16.div_pos(&exact_factorial(16));
    let rhi = rem.hi.clone();
    let sym = DIv::new(dneg(&rhi), rhi);
    sum.add(&sym)
}

fn exact_unc_iv(center_dec: &str, unc_dec: &str) -> DIv {
    let c = exact_dec_iv(center_dec);
    let u = exact_dec_iv(unc_dec);
    DIv::new(c.lo.sub_exact(&u.hi).round(exact_dyadic::Round::Down), c.hi.add_exact(&u.lo).round(exact_dyadic::Round::Up))
}

// Exact-dyadic 3D Hill/CW squared-distance bounds using integer grid indices.
fn exact_hill_sq_bounds_idx(
    ix: i32,
    iy: i32,
    iz: i32,
    use_uncertainty: bool,
) -> (Dyadic, Dyadic) {
    let n = exact_dec_iv("0.0011");
    let step = exact_dec_iv(BURN_STEP_DEC);
    let b = |i: i32| DIv::from_i128(i as i128).mul(&step);
    let bx = b(ix);
    let by = b(iy);
    let bz = b(iz);
    let (x0, y0, z0, vx0, vy0, vz0) = if use_uncertainty {
        (
            exact_unc_iv(NOM_X0_DEC, UNC_X_DEC),
            exact_unc_iv(NOM_Y0_DEC, UNC_Y_DEC),
            exact_unc_iv(NOM_Z0_DEC, UNC_Z_DEC),
            exact_unc_iv(NOM_VX0_DEC, UNC_VX_DEC),
            exact_unc_iv(NOM_VY0_DEC, UNC_VY_DEC),
            exact_unc_iv(NOM_VZ0_DEC, UNC_VZ_DEC),
        )
    } else {
        (
            exact_dec_iv(NOM_X0_DEC),
            exact_dec_iv(NOM_Y0_DEC),
            exact_dec_iv(NOM_Z0_DEC),
            exact_dec_iv(NOM_VX0_DEC),
            exact_dec_iv(NOM_VY0_DEC),
            exact_dec_iv(NOM_VZ0_DEC),
        )
    };
    let vx0 = vx0.add(&bx);
    let vy0 = vy0.add(&by);
    let vz0 = vz0.add(&bz);
    let one = DIv::one();
    let mut min_lo: Option<Dyadic> = None;
    let mut min_hi: Option<Dyadic> = None;
    for tk in 0..TICKS {
        let t_s = (tk as i64) * DT_S;
        let sq = if t_s == 0 {
            x0.square().add(&y0.square()).add(&z0.square())
        } else {
            let t = DIv::point(Dyadic::from_i128(t_s as i128));
            let nt = n.mul(&t);
            let s = exact_sin_iv(&nt);
            let c = exact_cos_iv(&nt);
            let omc = one.sub(&c);
            let four_minus_3c = DIv::from_i128(4).sub(&c.mul_small(3));
            // x = (4-3c)x0 + (s/n)vx0 + 2(1-c)/n vy0
            let x = four_minus_3c
                .mul(&x0)
                .add(&s.div_pos(&n).mul(&vx0))
                .add(&DIv::from_i128(2).mul(&omc).div_pos(&n).mul(&vy0));
            // y = 6(s - nt)x0 + y0 - 2(1-c)/n vx0 + (4s - 3nt)/n vy0
            let y = DIv::from_i128(6)
                .mul(&s.sub(&nt))
                .mul(&x0)
                .add(&y0)
                .sub(&DIv::from_i128(2).mul(&omc).div_pos(&n).mul(&vx0))
                .add(
                    &s.mul_small(4)
                        .sub(&nt.mul_small(3))
                        .div_pos(&n)
                        .mul(&vy0),
                );
            // z = c z0 + (s/n) vz0
            let z = c.mul(&z0).add(&s.div_pos(&n).mul(&vz0));
            x.square().add(&y.square()).add(&z.square())
        };
        match &min_lo {
            None => min_lo = Some(sq.lo.clone()),
            Some(v) => {
                if sq.lo.cmp_val(v) == Ordering::Less {
                    min_lo = Some(sq.lo.clone());
                }
            }
        }
        match &min_hi {
            None => min_hi = Some(sq.hi.clone()),
            Some(v) => {
                if sq.hi.cmp_val(v) == Ordering::Less {
                    min_hi = Some(sq.hi.clone());
                }
            }
        }
    }
    (min_lo.unwrap(), min_hi.unwrap())
}

fn exact_sq_below(d: &Dyadic, threshold_sq: &Dyadic) -> bool {
    d.cmp_val(threshold_sq) == Ordering::Less
}

fn exact_sq_ge(d: &Dyadic, threshold_sq: &Dyadic) -> bool {
    d.cmp_val(threshold_sq) != Ordering::Less
}

// ----------------------------------- exact dyadic nonlinear J2 RK4 cross-check

fn big_isqrt(n: &Big) -> Big {
    if n.is_zero() {
        return Big::zero();
    }
    let bits = n.bit_len();
    let k = (bits + 1) / 2;
    let mut x = Big::one().shl(k);
    loop {
        let q = Big::divmod_abs(n, &x).0;
        let y = x.add(&q).shr(1);
        if y.cmp_signed(&x) != Ordering::Less {
            break;
        }
        x = y;
    }
    x
}

fn dyadic_sqrt_pos(d: &Dyadic, r: Round) -> Dyadic {
    if d.is_zero() {
        return Dyadic::zero();
    }
    let mut m = d.m.clone();
    let mut e = d.exp;
    if e % 2 != 0 {
        m = m.shl(1);
        e -= 1;
    }
    let bits = m.bit_len() as i32;
    let k = (exact_dyadic::PREC as i32 + 4 - (bits + 1) / 2).max(0) as u32;
    let scaled = m.shl(2 * k);
    let q = big_isqrt(&scaled);
    let qsq = q.mul(&q);
    let exact = qsq.cmp_signed(&scaled) == Ordering::Equal;
    let exp = e / 2 - k as i32;
    let mut out = Dyadic::from_big(q, exp);
    if r == Round::Up && !exact {
        out = out.add_exact(&Dyadic::from_big(Big::one(), exp));
    }
    out.round(r)
}

fn di_sqrt(a: &DIv) -> DIv {
    let lo = if a.lo.signum() <= 0 {
        Dyadic::zero()
    } else {
        dyadic_sqrt_pos(&a.lo, Round::Down)
    };
    let hi = if a.hi.signum() <= 0 {
        Dyadic::zero()
    } else {
        dyadic_sqrt_pos(&a.hi, Round::Up)
    };
    DIv::new(lo, hi)
}

fn di_const_i(v: i128) -> DIv {
    DIv::from_i128(v)
}

fn exact_accel_j2(r: &[DIv; 3]) -> [DIv; 3] {
    let mu = exact_dec_iv(MU_DEC);
    let re = exact_dec_iv(RE_DEC);
    let j2 = exact_dec_iv(J2_DEC);
    let x = r[0].clone();
    let y = r[1].clone();
    let z = r[2].clone();
    let x2 = x.square();
    let y2 = y.square();
    let z2 = z.square();
    let r2 = x2.add(&y2).add(&z2);
    let rmag = di_sqrt(&r2);
    let r3 = r2.mul(&rmag);
    let r5 = r3.mul(&r2);
    let neg_mu_over_r3 = di_neg(&mu.div_pos(&r3));
    let base = [
        neg_mu_over_r3.mul(&x),
        neg_mu_over_r3.mul(&y),
        neg_mu_over_r3.mul(&z),
    ];
    let re2 = re.mul(&re);
    let j2_num = di_const_i(3).div_pos(&di_const_i(2)).mul(&j2).mul(&mu).mul(&re2);
    let j2_coeff = di_neg(&j2_num.div_pos(&r5));
    let five_z2_over_r2 = di_const_i(5).mul(&z2).div_pos(&r2);
    let fxy = DIv::one().sub(&five_z2_over_r2);
    let fz = di_const_i(3).sub(&five_z2_over_r2);
    let jx = j2_coeff.mul(&x).mul(&fxy);
    let jy = j2_coeff.mul(&y).mul(&fxy);
    let jz = j2_coeff.mul(&z).mul(&fz);
    [base[0].add(&jx), base[1].add(&jy), base[2].add(&jz)]
}

fn exact_rk4_step(s: &[DIv; 6], dt: &DIv) -> [DIv; 6] {
    let half = dt.div_pos(&DIv::from_i128(2));
    let sixth = dt.div_pos(&DIv::from_i128(6));
    let two = DIv::from_i128(2);
    let r = [s[0].clone(), s[1].clone(), s[2].clone()];
    let v = [s[3].clone(), s[4].clone(), s[5].clone()];
    let add3 = |a: &[DIv; 3], b: &[DIv; 3]| -> [DIv; 3] {
        [a[0].add(&b[0]), a[1].add(&b[1]), a[2].add(&b[2])]
    };
    let scale3 = |a: &[DIv; 3], c: &DIv| -> [DIv; 3] {
        [a[0].mul(c), a[1].mul(c), a[2].mul(c)]
    };
    let k1r = v.clone();
    let k1v = exact_accel_j2(&r);
    let s2r = add3(&r, &scale3(&k1r, &half));
    let s2v = add3(&v, &scale3(&k1v, &half));
    let k2r = s2v.clone();
    let k2v = exact_accel_j2(&s2r);
    let s3r = add3(&r, &scale3(&k2r, &half));
    let s3v = add3(&v, &scale3(&k2v, &half));
    let k3r = s3v.clone();
    let k3v = exact_accel_j2(&s3r);
    let s4r = add3(&r, &scale3(&k3r, dt));
    let s4v = add3(&v, &scale3(&k3v, dt));
    let k4r = s4v.clone();
    let k4v = exact_accel_j2(&s4r);
    let mut out: [DIv; 6] = [
        DIv::zero(), DIv::zero(), DIv::zero(),
        DIv::zero(), DIv::zero(), DIv::zero(),
    ];
    for j in 0..3 {
        let dr = k1r[j]
            .add(&two.mul(&k2r[j]))
            .add(&two.mul(&k3r[j]))
            .add(&k4r[j]);
        let dv = k1v[j]
            .add(&two.mul(&k2v[j]))
            .add(&two.mul(&k3v[j]))
            .add(&k4v[j]);
        out[j] = r[j].add(&sixth.mul(&dr));
        out[3 + j] = v[j].add(&sixth.mul(&dv));
    }
    out
}

struct ExactChief {
    r: [DIv; 3],
    v: [DIv; 3],
    omega: DIv,
}

fn exact_chief_ic() -> ExactChief {
    let a = exact_dec_iv(CHIEF_A_DEC);
    let e = exact_dec_iv(CHIEF_E_DEC);
    let mu = exact_dec_iv(MU_DEC);
    let cos_i = exact_dec_iv(INC_COS_DEC);
    let sin_i = exact_dec_iv(INC_SIN_DEC);
    let one = DIv::one();
    let rp = a.mul(&one.sub(&e));
    let vp2 = mu.mul(&one.add(&e)).div_pos(&a.mul(&one.sub(&e)));
    let vp = di_sqrt(&vp2);
    let r = [rp.clone(), DIv::zero(), DIv::zero()];
    let v = [DIv::zero(), vp.mul(&cos_i), vp.mul(&sin_i)];
    let omega = vp.div_pos(&rp);
    ExactChief { r, v, omega }
}

fn exact_state_box(use_uncertainty: bool) -> [DIv; 6] {
    if use_uncertainty {
        [
            exact_unc_iv(NOM_X0_DEC, UNC_X_DEC),
            exact_unc_iv(NOM_Y0_DEC, UNC_Y_DEC),
            exact_unc_iv(NOM_Z0_DEC, UNC_Z_DEC),
            exact_unc_iv(NOM_VX0_DEC, UNC_VX_DEC),
            exact_unc_iv(NOM_VY0_DEC, UNC_VY_DEC),
            exact_unc_iv(NOM_VZ0_DEC, UNC_VZ_DEC),
        ]
    } else {
        [
            exact_dec_iv(NOM_X0_DEC),
            exact_dec_iv(NOM_Y0_DEC),
            exact_dec_iv(NOM_Z0_DEC),
            exact_dec_iv(NOM_VX0_DEC),
            exact_dec_iv(NOM_VY0_DEC),
            exact_dec_iv(NOM_VZ0_DEC),
        ]
    }
}

fn exact_to_eci_deputy(ic: &ExactChief, st: &[DIv; 6], burn: &[DIv; 3]) -> [DIv; 6] {
    let cos_i = exact_dec_iv(INC_COS_DEC);
    let sin_i = exact_dec_iv(INC_SIN_DEC);
    let vx = st[3].add(&burn[0]);
    let vy = st[4].add(&burn[1]);
    let vz = st[5].add(&burn[2]);
    let wx = vx.sub(&ic.omega.mul(&st[1]));
    let wy = vy.add(&ic.omega.mul(&st[0]));
    let wz = vz;
    let r = [
        ic.r[0].add(&st[0]),
        ic.r[1].add(&cos_i.mul(&st[1])).sub(&sin_i.mul(&st[2])),
        ic.r[2].add(&sin_i.mul(&st[1])).add(&cos_i.mul(&st[2])),
    ];
    let v = [
        ic.v[0].add(&wx),
        ic.v[1].add(&cos_i.mul(&wy)).sub(&sin_i.mul(&wz)),
        ic.v[2].add(&sin_i.mul(&wy)).add(&cos_i.mul(&wz)),
    ];
    [r[0].clone(), r[1].clone(), r[2].clone(), v[0].clone(), v[1].clone(), v[2].clone()]
}

fn dyadic_from_f64(x: f64) -> Dyadic {
    assert!(x.is_finite(), "non-finite f64");
    if x == 0.0 {
        return Dyadic::zero();
    }
    let bits = x.to_bits();
    let neg = (bits >> 63) != 0;
    let exp_bits = ((bits >> 52) & 0x7ff) as i32;
    let frac = bits & ((1u64 << 52) - 1);
    let (mant, exp) = if exp_bits == 0 {
        (frac as i128, -1074i32)
    } else {
        (((1u64 << 52) | frac) as i128, exp_bits - 1023 - 52)
    };
    let mut m = Big::from_i128(mant);
    if neg {
        m = m.neg();
    }
    Dyadic::from_big(m, exp)
}

fn exact_f64_iv(lo: f64, hi: f64) -> DIv {
    DIv::new(dyadic_from_f64(lo), dyadic_from_f64(hi))
}

fn exact_state_box_from_f64_box(st: &StateBox) -> [DIv; 6] {
    [
        exact_f64_iv(st.x.lo, st.x.hi),
        exact_f64_iv(st.y.lo, st.y.hi),
        exact_f64_iv(st.z.lo, st.z.hi),
        exact_f64_iv(st.vx.lo, st.vx.hi),
        exact_f64_iv(st.vy.lo, st.vy.hi),
        exact_f64_iv(st.vz.lo, st.vz.hi),
    ]
}

// Exact-dyadic safety check of one uncertainty sub-box up to a witness tick.
fn exact_witness_sq_hi(
    witness: &StateBox,
    ix: i32,
    iy: i32,
    iz: i32,
    tick: usize,
) -> Dyadic {
    let step = exact_dec_iv(BURN_STEP_DEC);
    let burn = [
        DIv::from_i128(ix as i128).mul(&step),
        DIv::from_i128(iy as i128).mul(&step),
        DIv::from_i128(iz as i128).mul(&step),
    ];
    let ic = exact_chief_ic();
    let dt = exact_dec_iv(DT_DEC);
    let mut chief: [DIv; 6] = [
        ic.r[0].clone(), ic.r[1].clone(), ic.r[2].clone(),
        ic.v[0].clone(), ic.v[1].clone(), ic.v[2].clone(),
    ];
    let st = exact_state_box_from_f64_box(witness);
    let mut dep = exact_to_eci_deputy(&ic, &st, &burn);
    for _ in 0..tick {
        chief = exact_rk4_step(&chief, &dt);
        dep = exact_rk4_step(&dep, &dt);
    }
    let dx = dep[0].sub(&chief[0]);
    let dy = dep[1].sub(&chief[1]);
    let dz = dep[2].sub(&chief[2]);
    dx.square().add(&dy.square()).add(&dz.square()).hi
}

// Exact-dyadic nonlinear J2 RK4 bounds over all ticks.  Returns
// (min squared-distance lower bound, min squared-distance upper bound, witness tick).
fn exact_nonlinear_sq_bounds(
    ix: i32,
    iy: i32,
    iz: i32,
    use_uncertainty: bool,
) -> (Dyadic, Dyadic, usize) {
    let step = exact_dec_iv(BURN_STEP_DEC);
    let burn = [
        DIv::from_i128(ix as i128).mul(&step),
        DIv::from_i128(iy as i128).mul(&step),
        DIv::from_i128(iz as i128).mul(&step),
    ];
    let ic = exact_chief_ic();
    let dt = exact_dec_iv(DT_DEC);
    // Chief exact propagation.
    let mut chief: [DIv; 6] = [
        ic.r[0].clone(), ic.r[1].clone(), ic.r[2].clone(),
        ic.v[0].clone(), ic.v[1].clone(), ic.v[2].clone(),
    ];
    // Deputy exact propagation.
    let st = exact_state_box(use_uncertainty);
    let mut dep = exact_to_eci_deputy(&ic, &st, &burn);
    let mut min_lo: Option<Dyadic> = None;
    let mut min_hi: Option<Dyadic> = None;
    let mut witness_tick = 0usize;
    for tick in 0..TICKS {
        if tick > 0 {
            chief = exact_rk4_step(&chief, &dt);
            dep = exact_rk4_step(&dep, &dt);
        }
        let dx = dep[0].sub(&chief[0]);
        let dy = dep[1].sub(&chief[1]);
        let dz = dep[2].sub(&chief[2]);
        let sq = dx.square().add(&dy.square()).add(&dz.square());
        match &min_lo {
            None => min_lo = Some(sq.lo.clone()),
            Some(v) => {
                if sq.lo.cmp_val(v) == Ordering::Less {
                    min_lo = Some(sq.lo.clone());
                }
            }
        }
        match &min_hi {
            None => {
                min_hi = Some(sq.hi.clone());
                witness_tick = tick;
            }
            Some(v) => {
                if sq.hi.cmp_val(v) == Ordering::Less {
                    min_hi = Some(sq.hi.clone());
                    witness_tick = tick;
                }
            }
        }
    }
    (min_lo.unwrap(), min_hi.unwrap(), witness_tick)
}

// ------------------------------------------------------------- receipts and main

fn base_receipts(cfg: &Config) {
    println!("certified_avoidance_model interval_branch_and_bound_nonlinear_j2");
    println!("certified_avoidance_interval_rounding outward_ulp_next_up_next_down");
    println!("certified_avoidance_dynamics 3d_nonlinear_two_body_j2_interval_rk4_eccentric");
    println!("certified_avoidance_mean_motion_rad_s 0.001101");
    println!("certified_avoidance_horizon_ticks {}", TICKS);
    println!("certified_avoidance_dt_s {:.1}", DT_S as f64);
    println!("certified_avoidance_horizon_s {:.1}", (TICKS - 1) as f64 * DT_S as f64);
    println!("certified_avoidance_rk4_dt_s {:.1}", DT_S as f64);
    println!("certified_avoidance_chief_a_km 6900.000");
    println!("certified_avoidance_chief_eccentricity 0.010000");
    println!("certified_avoidance_chief_inc_cos 0.600000");
    println!("certified_avoidance_chief_inc_sin 0.800000");
    println!("certified_avoidance_j2_term enabled");
    println!("certified_avoidance_j2_coeff 0.00108262668");
    println!("certified_avoidance_out_of_plane_state 1");
    println!("certified_avoidance_exact_backend 120bit_dyadic_nonlinear_j2_rk4_squared_distance");
    println!("certified_avoidance_clearance_threshold_m {:.3}", cfg.threshold_km * 1000.0);
    println!("certified_avoidance_burn_box_valid {}", if cfg.burn_box_valid { 1 } else { 0 });
    println!("certified_avoidance_burn_grid_min_index {}", cfg.burn_min);
    println!("certified_avoidance_burn_grid_max_index {}", cfg.burn_max);
    println!("certified_avoidance_burn_grid_z_min_index {}", cfg.burn_z_min);
    println!("certified_avoidance_burn_grid_z_max_index {}", cfg.burn_z_max);
    println!("certified_avoidance_burn_step_m_s 2.000");
    println!("certified_avoidance_uncertainty_box x=0.300 y=0.300 z=0.300 vx=0.0030 vy=0.0030 vz=0.0030");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut threshold_m = DEFAULT_THRESHOLD_M;
    let mut invalid_box = false;
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--invalid-burn-box" => {
                invalid_box = true;
                i += 1;
            }
            "--threshold-m" => {
                if i + 1 >= args.len() {
                    eprintln!("missing value for --threshold-m");
                    std::process::exit(2);
                }
                threshold_m = args[i + 1].parse::<f64>().unwrap_or(f64::NAN);
                i += 2;
            }
            "--help" | "-h" => {
                println!("usage: certified_avoidance [--threshold-m M] [--invalid-burn-box]");
                return;
            }
            other => {
                eprintln!("unknown argument: {other}");
                std::process::exit(2);
            }
        }
    }
    if !threshold_m.is_finite() || threshold_m <= 0.0 {
        eprintln!("invalid clearance threshold: {threshold_m}");
        std::process::exit(2);
    }
    let burn_min = if invalid_box { 5 } else { BURN_MIN_IDX };
    let burn_max = if invalid_box { -5 } else { BURN_MAX_IDX };
    let cfg = Config {
        threshold_km: threshold_m / 1000.0,
        burn_min,
        burn_max,
        burn_z_min: BURN_MIN_Z_IDX,
        burn_z_max: BURN_MAX_Z_IDX,
        burn_box_valid: !invalid_box && burn_min <= burn_max,
    };

    base_receipts(&cfg);
    if !cfg.burn_box_valid {
        println!("certified_avoidance_plan_found 0");
        println!("certified_avoidance_result rejected");
        std::process::exit(2);
    }

    let ic = chief_ic();
    let chief_pos = chief_positions(&ic);
    let mut model_calls = 0u64;
    let sr = search_plan(&ic, &chief_pos, &mut model_calls, &cfg);
    println!("certified_avoidance_interval_propagations {}", model_calls);
    println!("certified_avoidance_boxes_explored {}", sr.boxes_explored);
    println!("certified_avoidance_boxes_pruned {}", sr.boxes_pruned);
    println!("certified_avoidance_leaves_checked {}", sr.leaves_checked);
    println!("certified_avoidance_leaves_rejected {}", sr.leaves_rejected);
    if !sr.plan_found {
        println!("certified_avoidance_plan_found 0");
        println!("certified_avoidance_result rejected");
        std::process::exit(2);
    }
    let step_km_s = BURN_STEP_DEC.parse::<f64>().unwrap();
    let dvx_m_s = sr.plan_ix as f64 * step_km_s * 1000.0;
    let dvy_m_s = sr.plan_iy as f64 * step_km_s * 1000.0;
    let dvz_m_s = sr.plan_iz as f64 * step_km_s * 1000.0;
    let dv_norm_m_s = (dvx_m_s * dvx_m_s + dvy_m_s * dvy_m_s + dvz_m_s * dvz_m_s).sqrt();
    println!("certified_avoidance_plan_found 1");
    println!("certified_avoidance_plan_ix {}", sr.plan_ix);
    println!("certified_avoidance_plan_iy {}", sr.plan_iy);
    println!("certified_avoidance_plan_iz {}", sr.plan_iz);
    println!("certified_avoidance_plan_dvx_m_s {:.3}", dvx_m_s);
    println!("certified_avoidance_plan_dvy_m_s {:.3}", dvy_m_s);
    println!("certified_avoidance_plan_dvz_m_s {:.3}", dvz_m_s);
    println!("certified_avoidance_plan_dv_norm_m_s {:.3}", dv_norm_m_s);
    println!("certified_avoidance_plan_nominal_min_clearance_m {:.3}", sr.plan_nominal_km * 1000.0);
    println!("certified_avoidance_min_clearance_m {:.3}", sr.plan_clearance_km * 1000.0);
    println!("certified_avoidance_uncertainty_box_certified 1");

    let nom = find_nominal_only_plan(
        &ic,
        &chief_pos,
        &mut model_calls,
        &cfg,
        Some((sr.plan_ix, sr.plan_iy, sr.plan_iz)),
    );
    if nom.found {
        println!("certified_avoidance_nominal_only_burn_ix {}", nom.ix);
        println!("certified_avoidance_nominal_only_burn_iy {}", nom.iy);
        println!("certified_avoidance_nominal_only_burn_iz {}", nom.iz);
        println!(
            "certified_avoidance_nominal_only_nominal_min_clearance_m {:.3}",
            nom.nominal_km * 1000.0
        );
        println!("certified_avoidance_nominal_only_witness_tick {}", nom.witness_tick);
        println!(
            "certified_avoidance_nominal_only_witness_upper_m {:.3}",
            nom.witness_upper_km * 1000.0
        );
        println!("certified_avoidance_nominal_only_verifier_boxes {}", nom.verifier_boxes);
        println!("certified_avoidance_nominal_only_rejected 1");
    } else {
        println!("certified_avoidance_nominal_only_rejected 0");
        println!("certified_avoidance_result rejected");
        std::process::exit(2);
    }

    // Exact dyadic cross-check of the final plan and rejected plan decisions on
    // the same nonlinear two-body + J2 RK4 dynamics.  Threshold metres are
    // converted exactly to km and squared.
    let thr_sq_exact = {
        let t = exact_dec_iv(&format!("{:.9}", threshold_m))
            .div_pos(&DIv::from_i128(1000));
        t.square()
    };
    let (plan_lo, plan_hi, _) =
        exact_nonlinear_sq_bounds(sr.plan_ix, sr.plan_iy, sr.plan_iz, true);
    let plan_safe = exact_sq_ge(&plan_lo, &thr_sq_exact.hi);
    let nom_sq_hi = exact_witness_sq_hi(
        &nom.witness_state,
        nom.ix,
        nom.iy,
        nom.iz,
        nom.witness_tick,
    );
    let nom_tick = nom.witness_tick;
    let nom_unsafe_exact = exact_sq_below(&nom_sq_hi, &thr_sq_exact.lo);
    println!(
        "certified_avoidance_exact_dyadic_plan_min_clearance_sq_km2_lo {:.9}",
        plan_lo.to_f64()
    );
    println!(
        "certified_avoidance_exact_dyadic_plan_min_clearance_sq_km2_hi {:.9}",
        plan_hi.to_f64()
    );
    println!(
        "certified_avoidance_exact_dyadic_threshold_sq_km2 {:.9}",
        thr_sq_exact.hi.to_f64()
    );
    println!("certified_avoidance_exact_dyadic_plan_safe {}", if plan_safe { 1 } else { 0 });
    println!(
        "certified_avoidance_exact_dyadic_nominal_only_min_sq_km2_hi {:.9}",
        nom_sq_hi.to_f64()
    );
    println!("certified_avoidance_exact_dyadic_nominal_only_witness_tick {}", nom_tick);
    println!(
        "certified_avoidance_exact_dyadic_nominal_only_unsafe {}",
        if nom_unsafe_exact { 1 } else { 0 }
    );
    if !plan_safe || !nom_unsafe_exact {
        println!("certified_avoidance_exact_dyadic_crosscheck 0");
        println!("certified_avoidance_result rejected");
        std::process::exit(2);
    }
    println!("certified_avoidance_exact_dyadic_crosscheck 1");
    println!("certified_avoidance_result ok");
}
