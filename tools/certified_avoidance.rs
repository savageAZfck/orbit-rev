// certified_avoidance.rs - formally verified collision-free avoidance planner
// for a 2D Clohessy-Wiltshire (CW) relative-motion encounter, pure Rust std.
//
// The tool performs two nested interval branch-and-bound searches with
// outward-rounded f64 interval arithmetic:
//
//   1. Outer search over an integer burn grid (dvx, dvy in [-10, 10] at
//      2 m/s per step).  For a burn sub-box, an interval upper bound on the
//      best achievable minimum clearance in that sub-box is computed.  Nodes
//      whose upper bound is below the clearance threshold (or cannot beat the
//      best certified clearance) are pruned.  Leaves are certified exactly.
//
//   2. Inner verifier over the navigation/state uncertainty box
//      (x, y, vx, vy).  For each candidate burn, interval propagation over all
//      ticks of the horizon either proves:
//        SAFE      : every state in the uncertainty box clears the threshold
//                    at every tick (lower-bound enclosures); or
//        UNSAFE    : an interval sub-box has an upper bound below threshold
//                    (so at least one uncertainty state violates clearance);
//        UNRESOLVED: budget/depth exhausted, treated as NOT safe (fail closed).
//
// Every f64 interval operation widens its result by one ulp on each side
// (`next_down`/`next_up`).  sin/cos are enclosed with Taylor polynomials and a
// rigorous Lagrange remainder bound.  Constants entered as decimal strings are
// enclosed by one ulp on each side of the nearest f64.
//
// CW in-plane equations (LVLH, circular chief orbit, mean motion n):
//   x(t) = (4 - 3 cos nt) x0 + (sin nt)/n vx0 + 2(1 - cos nt)/n vy0
//   y(t) = 6(sin nt - nt) x0 + y0 - 2(1 - cos nt)/n vx0
//          + (4 sin nt - 3 nt)/n vy0
// with the impulsive burn added to (vx0, vy0) at t = 0.
//
// Compile: rustc -O --edition 2021 tools/certified_avoidance.rs -o build/certified_avoidance

use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::env;

const TICKS: usize = 61; // t = 0, 5, ..., 300 s
const DT_S: i64 = 5;
const BURN_STEP_DEC: &str = "0.002"; // km/s per grid index = 2 m/s
const N_DEC: &str = "0.0011"; // mean motion rad/s (LEO)
const NOM_X0_DEC: &str = "1.5";
const NOM_Y0_DEC: &str = "1.0";
const NOM_VX0_DEC: &str = "-0.025";
const NOM_VY0_DEC: &str = "-0.005";
const UNC_X_DEC: &str = "0.15";
const UNC_Y_DEC: &str = "0.15";
const UNC_VX_DEC: &str = "0.0015";
const UNC_VY_DEC: &str = "0.0015";
const DEFAULT_THRESHOLD_M: f64 = 1500.0;
const BURN_MIN_IDX: i32 = -10;
const BURN_MAX_IDX: i32 = 10;
const VERIFY_MAX_DEPTH: usize = 40;
const VERIFY_MAX_BOXES: usize = 2_000_000;
const SEARCH_MAX_NODES: usize = 200_000;

// ---------------------------------------------------------------- interval arithmetic

#[derive(Clone, Copy, Debug)]
struct Iv {
    lo: f64,
    hi: f64,
}

fn next_up(x: f64) -> f64 {
    if x.is_nan() || x == f64::INFINITY {
        return x;
    }
    if x == 0.0 {
        return f64::from_bits(1); // smallest positive subnormal
    }
    if x > 0.0 {
        f64::from_bits(x.to_bits() + 1)
    } else {
        f64::from_bits(x.to_bits() - 1)
    }
}

fn next_down(x: f64) -> f64 {
    if x.is_nan() || x == f64::NEG_INFINITY {
        return x;
    }
    if x == 0.0 {
        return -f64::from_bits(1);
    }
    if x > 0.0 {
        f64::from_bits(x.to_bits() - 1)
    } else {
        f64::from_bits(x.to_bits() + 1)
    }
}

impl Iv {
    fn new(lo: f64, hi: f64) -> Iv {
        assert!(lo.is_finite() && hi.is_finite(), "non-finite interval endpoint");
        assert!(lo <= hi, "reversed interval: [{lo}, {hi}]");
        Iv { lo, hi }
    }

    fn point(x: f64) -> Iv {
        assert!(x.is_finite(), "non-finite point");
        Iv { lo: x, hi: x }
    }

    // Enclose a decimal literal: nearest f64 widened by one ulp on each side.
    fn decimal(s: &str) -> Iv {
        let x: f64 = s.parse().expect("bad decimal literal");
        Iv::new(next_down(x), next_up(x))
    }

    fn add(self, o: Iv) -> Iv {
        Iv::new(next_down(self.lo + o.lo), next_up(self.hi + o.hi))
    }

    fn sub(self, o: Iv) -> Iv {
        Iv::new(next_down(self.lo - o.hi), next_up(self.hi - o.lo))
    }

    fn neg(self) -> Iv {
        Iv::new(-self.hi, -self.lo)
    }

    fn mul(self, o: Iv) -> Iv {
        let p = [
            self.lo * o.lo,
            self.lo * o.hi,
            self.hi * o.lo,
            self.hi * o.hi,
        ];
        for v in p {
            assert!(v.is_finite(), "non-finite interval product");
        }
        let mut mn = p[0];
        let mut mx = p[0];
        for v in p.iter().skip(1) {
            if *v < mn {
                mn = *v;
            }
            if *v > mx {
                mx = *v;
            }
        }
        Iv::new(next_down(mn), next_up(mx))
    }

    fn div(self, o: Iv) -> Iv {
        assert!(
            !(o.lo <= 0.0 && o.hi >= 0.0),
            "interval division by interval containing zero"
        );
        let q = [
            self.lo / o.lo,
            self.lo / o.hi,
            self.hi / o.lo,
            self.hi / o.hi,
        ];
        for v in q {
            assert!(v.is_finite(), "non-finite interval quotient");
        }
        let mut mn = q[0];
        let mut mx = q[0];
        for v in q.iter().skip(1) {
            if *v < mn {
                mn = *v;
            }
            if *v > mx {
                mx = *v;
            }
        }
        Iv::new(next_down(mn), next_up(mx))
    }

    fn sqrt(self) -> Iv {
        assert!(self.hi >= 0.0, "sqrt of negative interval");
        if self.hi <= 0.0 {
            return Iv::point(0.0);
        }
        let lo = if self.lo <= 0.0 {
            0.0
        } else {
            next_down(self.lo.sqrt())
        };
        let hi = next_up(self.hi.sqrt());
        Iv::new(lo.max(0.0), hi)
    }

    fn abs(self) -> Iv {
        if self.lo >= 0.0 {
            self
        } else if self.hi <= 0.0 {
            Iv::new(-self.hi, -self.lo)
        } else {
            Iv::new(0.0, next_up(self.hi.max(-self.lo)))
        }
    }

    fn width(self) -> f64 {
        self.hi - self.lo
    }

    fn mid(self) -> f64 {
        0.5 * (self.lo + self.hi)
    }
}

fn dist_iv(p: (Iv, Iv)) -> Iv {
    let dx = p.0.abs();
    let dy = p.1.abs();
    // Squaring a nonnegative interval is monotone; ordinary mul is safe.
    dx.mul(dx).add(dy.mul(dy)).sqrt()
}

// ---------------------------------------------------------------- rigorous sin/cos

fn factorial_iv(n: u32) -> Iv {
    let mut f = Iv::point(1.0);
    for k in 2..=n {
        f = f.mul(Iv::point(k as f64));
    }
    f
}

// Enclose sin(x) for an interval x with |x| <= ~0.4 (our horizon: n*t <= 0.33).
// Uses Taylor degree 13 plus |x|^15/15! Lagrange remainder bound.
fn sin_iv(x: Iv) -> Iv {
    let x2 = x.mul(x);
    let mut power = x; // x^1
    let mut sum = x;
    let mut k = 1u32; // exponent 2k+1 = 3,5,...,13
    while k <= 6 {
        power = power.mul(x2); // x^(2k+1)
        let term = power.div(factorial_iv(2 * k + 1));
        if k % 2 == 1 {
            sum = sum.sub(term);
        } else {
            sum = sum.add(term);
        }
        k += 1;
    }
    // |remainder| <= |x|^15 / 15!
    let xmax = next_up(x.lo.abs().max(x.hi.abs()));
    let mut p15 = Iv::point(1.0);
    for _ in 0..15 {
        p15 = p15.mul(Iv::point(xmax));
    }
    let rem = p15.div(factorial_iv(15));
    let r = next_up(rem.hi.max(0.0));
    sum.add(Iv::new(-r, r))
}

// Enclose cos(x) with Taylor degree 14 plus |x|^16/16! remainder bound.
fn cos_iv(x: Iv) -> Iv {
    let x2 = x.mul(x);
    let mut power = Iv::point(1.0); // x^0
    let mut sum = Iv::point(1.0);
    let mut k = 1u32; // exponent 2k = 2,4,...,14
    while k <= 7 {
        power = power.mul(x2);
        let term = power.div(factorial_iv(2 * k));
        if k % 2 == 1 {
            sum = sum.sub(term);
        } else {
            sum = sum.add(term);
        }
        k += 1;
    }
    let xmax = next_up(x.lo.abs().max(x.hi.abs()));
    let mut p16 = Iv::point(1.0);
    for _ in 0..16 {
        p16 = p16.mul(Iv::point(xmax));
    }
    let rem = p16.div(factorial_iv(16));
    let r = next_up(rem.hi.max(0.0));
    sum.add(Iv::new(-r, r))
}

fn scale_iv(a: Iv, c: f64) -> Iv {
    a.mul(Iv::point(c))
}

// ---------------------------------------------------------------- CW dynamics

#[derive(Clone, Copy, Debug)]
struct CwCoefs {
    axx: Iv,
    axvx: Iv,
    axvy: Iv,
    ayx: Iv,
    ayvx: Iv,
    ayvy: Iv,
}

fn cw_coefficients(n: Iv, t_s: i64) -> CwCoefs {
    if t_s == 0 {
        // Exact identities: sin(0)=0, cos(0)=1, nt=0.
        let one = Iv::point(1.0);
        let zero = Iv::point(0.0);
        return CwCoefs {
            axx: one,                    // 4 - 3*1
            axvx: zero,                  // sin(0)/n
            axvy: zero,                  // 2(1-cos0)/n
            ayx: zero,                   // 6(sin0 - 0)
            ayvx: zero,                  // -2(1-cos0)/n
            ayvy: zero,                  // (4*sin0 - 3*0)/n
        };
    }
    let t_iv = Iv::point(t_s as f64); // exact integer seconds
    let nt = n.mul(t_iv);
    let s = sin_iv(nt);
    let c = cos_iv(nt);
    let one_minus_c = Iv::point(1.0).sub(c);
    let two_omc = scale_iv(one_minus_c, 2.0);
    let axx = Iv::point(4.0).sub(scale_iv(c, 3.0));
    let axvx = s.div(n);
    let axvy = two_omc.div(n);
    let ayx = scale_iv(s.sub(nt), 6.0);
    let ayvx = two_omc.neg().div(n);
    let ayvy = scale_iv(s, 4.0).sub(scale_iv(nt, 3.0)).div(n);
    CwCoefs {
        axx,
        axvx,
        axvy,
        ayx,
        ayvx,
        ayvy,
    }
}

fn build_coefficients() -> Vec<CwCoefs> {
    let n = Iv::decimal(N_DEC);
    (0..TICKS)
        .map(|i| cw_coefficients(n, i as i64 * DT_S))
        .collect()
}

#[derive(Clone, Copy, Debug)]
struct StateBox {
    x: Iv,
    y: Iv,
    vx: Iv,
    vy: Iv,
}

#[derive(Clone, Copy, Debug)]
struct Config {
    threshold_km: f64,
    burn_min: i32,
    burn_max: i32,
    burn_box_valid: bool,
}

impl StateBox {
    fn nominal() -> StateBox {
        StateBox {
            x: Iv::decimal(NOM_X0_DEC),
            y: Iv::decimal(NOM_Y0_DEC),
            vx: Iv::decimal(NOM_VX0_DEC),
            vy: Iv::decimal(NOM_VY0_DEC),
        }
    }

    fn uncertainty() -> StateBox {
        let n = StateBox::nominal();
        let ux = Iv::decimal(UNC_X_DEC);
        let uy = Iv::decimal(UNC_Y_DEC);
        let uvx = Iv::decimal(UNC_VX_DEC);
        let uvy = Iv::decimal(UNC_VY_DEC);
        fn plus_minus(c: Iv, u: Iv) -> Iv {
            Iv::new(next_down(c.lo - u.hi), next_up(c.hi + u.hi))
        }
        StateBox {
            x: plus_minus(n.x, ux),
            y: plus_minus(n.y, uy),
            vx: plus_minus(n.vx, uvx),
            vy: plus_minus(n.vy, uvy),
        }
    }

    fn width_norm(&self) -> [f64; 4] {
        [
            self.x.width(),
            self.y.width(),
            self.vx.width(),
            self.vy.width(),
        ]
    }

    fn split_largest(&self) -> (StateBox, StateBox) {
        // Normalize by initial uncertainty widths so every dimension is
        // bisected at the same relative rate.
        let base = StateBox::uncertainty();
        let w = self.width_norm();
        let base_w = base.width_norm();
        let mut dim = 0usize;
        let mut best = -1.0f64;
        for i in 0..4 {
            let rel = if base_w[i] > 0.0 { w[i] / base_w[i] } else { 0.0 };
            if rel > best {
                best = rel;
                dim = i;
            }
        }
        let mut a = *self;
        let mut b = *self;
        match dim {
            0 => {
                let m = self.x.mid();
                a.x.hi = m;
                b.x.lo = m;
            }
            1 => {
                let m = self.y.mid();
                a.y.hi = m;
                b.y.lo = m;
            }
            2 => {
                let m = self.vx.mid();
                a.vx.hi = m;
                b.vx.lo = m;
            }
            _ => {
                let m = self.vy.mid();
                a.vy.hi = m;
                b.vy.lo = m;
            }
        }
        (a, b)
    }

}

fn burn_interval_km_s(ix_lo: i32, ix_hi: i32, iy_lo: i32, iy_hi: i32) -> (Iv, Iv) {
    let step = Iv::decimal(BURN_STEP_DEC);
    let ix = Iv::new(ix_lo as f64, ix_hi as f64).mul(step);
    let iy = Iv::new(iy_lo as f64, iy_hi as f64).mul(step);
    (ix, iy)
}

fn position_at(coef: &CwCoefs, st: &StateBox, burn: (Iv, Iv)) -> (Iv, Iv) {
    let vx = st.vx.add(burn.0);
    let vy = st.vy.add(burn.1);
    let x = coef
        .axx
        .mul(st.x)
        .add(coef.axvx.mul(vx))
        .add(coef.axvy.mul(vy));
    let y = coef
        .ayx
        .mul(st.x)
        .add(st.y)
        .add(coef.ayvx.mul(vx))
        .add(coef.ayvy.mul(vy));
    (x, y)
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
    },
    Unresolved,
}

#[derive(Clone, Copy, Debug)]
struct QBox {
    ub: f64, // smallest upper bound on distance over ticks for this state box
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
        // BinaryHeap is a max-heap: invert so the smallest ub pops first.
        other
            .ub
            .total_cmp(&self.ub)
            .then_with(|| other.seq.cmp(&self.seq))
    }
}

fn eval_box_bounds(coefs: &[CwCoefs], st: &StateBox, burn: (Iv, Iv)) -> (f64, f64) {
    // Returns (min over ticks of dist lower, min over ticks of dist upper).
    let mut lb_min = f64::INFINITY;
    let mut ub_min = f64::INFINITY;
    for c in coefs {
        let d = dist_iv(position_at(c, st, burn));
        if d.lo < lb_min {
            lb_min = d.lo;
        }
        if d.hi < ub_min {
            ub_min = d.hi;
        }
    }
    (lb_min, ub_min)
}

fn verify_uncertainty_box(
    coefs: &[CwCoefs],
    burn: (Iv, Iv),
    threshold_km: f64,
) -> Verify {
    let initial = StateBox::uncertainty();
    let mut heap: BinaryHeap<QBox> = BinaryHeap::new();
    let (_, ub) = eval_box_bounds(coefs, &initial, burn);
    let mut seq = 0u64;
    seq += 1;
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
        let mut lb_min = f64::INFINITY;
        let mut witness_ub = f64::INFINITY;
        let mut witness_tick = 0usize;
        let mut unsafe_found = false;
        for (i, c) in coefs.iter().enumerate() {
            let d = dist_iv(position_at(c, &item.st, burn));
            if d.lo < lb_min {
                lb_min = d.lo;
            }
            if d.hi < witness_ub {
                witness_ub = d.hi;
                witness_tick = i;
            }
            if d.hi < threshold_km {
                // Every state in this sub-box is below threshold at tick i.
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
            };
        }
        if lb_min >= threshold_km {
            // Certified safe leaf box.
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
            let (_, cub) = eval_box_bounds(coefs, &child, burn);
            // Smallest upper bound pops first, guiding the search toward
            // potential unsafe witnesses while preserving full coverage.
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
fn nominal_clearance(coefs: &[CwCoefs], burn: (Iv, Iv)) -> (f64, f64) {
    let st = StateBox::nominal();
    let mut lb = f64::INFINITY;
    let mut ub = f64::INFINITY;
    for c in coefs {
        let d = dist_iv(position_at(c, &st, burn));
        if d.lo < lb {
            lb = d.lo;
        }
        if d.hi < ub {
            ub = d.hi;
        }
    }
    (lb, ub)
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
        // Max-heap by ub (best candidate upper bound first).
        self.ub
            .total_cmp(&other.ub)
            .then_with(|| other.seq.cmp(&self.seq))
    }
}

fn burn_node_upper_bound(coefs: &[CwCoefs], n: &BurnNode) -> f64 {
    // Rigorous upper bound on min-clearance for every burn in this grid box.
    // For any candidate burn b in the burn interval and any uncertainty state
    // s, max_{s,b} |p(t)| >= |p_b(t)| >= min_t |p_b(t)|.  Thus
    // min_t max_{s,b} |p(t)| is an upper bound on every candidate's minimum
    // clearance over the uncertainty box.
    let burn = burn_interval_km_s(n.ix0, n.ix1, n.iy0, n.iy1);
    let st = StateBox::uncertainty();
    let mut ub = f64::INFINITY;
    for c in coefs {
        let d = dist_iv(position_at(c, &st, burn));
        if d.hi < ub {
            ub = d.hi;
        }
    }
    ub
}

struct SearchResult {
    plan_found: bool,
    plan_ix: i32,
    plan_iy: i32,
    plan_clearance_km: f64,
    plan_nominal_km: f64,
    boxes_explored: u64,
    boxes_pruned: u64,
    leaves_checked: u64,
    leaves_rejected: u64,
}

fn search_plan(coefs: &[CwCoefs], cfg: &Config) -> SearchResult {
    let mut res = SearchResult {
        plan_found: false,
        plan_ix: 0,
        plan_iy: 0,
        plan_clearance_km: -1.0,
        plan_nominal_km: -1.0,
        boxes_explored: 0,
        boxes_pruned: 0,
        leaves_checked: 0,
        leaves_rejected: 0,
    };
    if !cfg.burn_box_valid || cfg.burn_min > cfg.burn_max {
        return res;
    }
    let root = BurnNode {
        ub: f64::INFINITY,
        seq: 0,
        ix0: cfg.burn_min,
        ix1: cfg.burn_max,
        iy0: cfg.burn_min,
        iy1: cfg.burn_max,
    };
    let root = {
        let ub = burn_node_upper_bound(coefs, &root);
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
        // Prune if no burn in this box can reach the threshold or beat best.
        if node.ub < cfg.threshold_km
            || (res.plan_found && node.ub <= best_cert)
        {
            res.boxes_pruned += 1;
            continue;
        }
        if node.ix0 == node.ix1 && node.iy0 == node.iy1 {
            res.leaves_checked += 1;
            let burn = burn_interval_km_s(node.ix0, node.ix0, node.iy0, node.iy0);
            let (nom_lb, _) = nominal_clearance(coefs, burn);
            if nom_lb < cfg.threshold_km {
                res.leaves_rejected += 1;
                continue;
            }
            match verify_uncertainty_box(coefs, burn, cfg.threshold_km) {
                Verify::Safe {
                    min_clearance_lb_km,
                } => {
                    if min_clearance_lb_km >= cfg.threshold_km
                        && min_clearance_lb_km > best_cert
                    {
                        best_cert = min_clearance_lb_km;
                        res.plan_found = true;
                        res.plan_ix = node.ix0;
                        res.plan_iy = node.iy0;
                        res.plan_clearance_km = min_clearance_lb_km;
                        res.plan_nominal_km = nom_lb;
                    }
                }
                Verify::Unsafe { .. } | Verify::Unresolved => {
                    res.leaves_rejected += 1;
                }
            }
            continue;
        }
        // Split the longer integer dimension.
        let wx = node.ix1 - node.ix0;
        let wy = node.iy1 - node.iy0;
        let mut children: Vec<BurnNode> = Vec::with_capacity(2);
        if wx >= wy && wx > 0 {
            let mid = node.ix0 + wx / 2;
            children.push(BurnNode {
                ub: 0.0,
                seq,
                ix0: node.ix0,
                ix1: mid,
                iy0: node.iy0,
                iy1: node.iy1,
            });
            seq += 1;
            children.push(BurnNode {
                ub: 0.0,
                seq,
                ix0: mid + 1,
                ix1: node.ix1,
                iy0: node.iy0,
                iy1: node.iy1,
            });
            seq += 1;
        } else {
            let mid = node.iy0 + wy / 2;
            children.push(BurnNode {
                ub: 0.0,
                seq,
                ix0: node.ix0,
                ix1: node.ix1,
                iy0: node.iy0,
                iy1: mid,
            });
            seq += 1;
            children.push(BurnNode {
                ub: 0.0,
                seq,
                ix0: node.ix0,
                ix1: node.ix1,
                iy0: mid + 1,
                iy1: node.iy1,
            });
            seq += 1;
        }
        for mut ch in children {
            ch.ub = burn_node_upper_bound(coefs, &ch);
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
    nominal_km: f64,
    witness_tick: usize,
    witness_upper_km: f64,
    verifier_boxes: u64,
}

fn find_nominal_only_plan(
    coefs: &[CwCoefs],
    cfg: &Config,
    certified: Option<(i32, i32)>,
) -> NominalOnly {
    let mut out = NominalOnly {
        found: false,
        ix: 0,
        iy: 0,
        nominal_km: 0.0,
        witness_tick: 0,
        witness_upper_km: 0.0,
        verifier_boxes: 0,
    };
    if !cfg.burn_box_valid || cfg.burn_min > cfg.burn_max {
        return out;
    }
    // Collect candidates whose nominal center trajectory clears the threshold
    // with at least 50 m margin, sorted nearest-to-threshold first.  This is
    // an algorithmic search; no plan is hardcoded.
    let margin = 0.05; // km
    let mut cands: Vec<(f64, i32, i32)> = Vec::new();
    for ix in cfg.burn_min..=cfg.burn_max {
        for iy in cfg.burn_min..=cfg.burn_max {
            if Some((ix, iy)) == certified {
                continue;
            }
            let burn = burn_interval_km_s(ix, ix, iy, iy);
            let (lb, _) = nominal_clearance(coefs, burn);
            if lb >= cfg.threshold_km + margin {
                cands.push((lb, ix, iy));
            }
        }
    }
    cands.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut tries = 0usize;
    for (lb, ix, iy) in cands {
        if tries >= 200 {
            break;
        }
        tries += 1;
        let burn = burn_interval_km_s(ix, ix, iy, iy);
        match verify_uncertainty_box(coefs, burn, cfg.threshold_km) {
            Verify::Unsafe {
                witness_tick,
                witness_clearance_ub_km,
                boxes,
            } => {
                out.found = true;
                out.ix = ix;
                out.iy = iy;
                out.nominal_km = lb;
                out.witness_tick = witness_tick;
                out.witness_upper_km = witness_clearance_ub_km;
                out.verifier_boxes = boxes;
                break;
            }
            Verify::Safe { .. } => {
                // This nominal plan is in fact certifiably safe; keep looking.
            }
            Verify::Unresolved => {
                // Fail closed: an unresolved plan is not accepted as safe, but
                // for the explicit nominal-only receipt we want a proved Unsafe
                // uncertainty-box witness, so continue searching.
            }
        }
    }
    out
}

fn base_receipts(cfg: &Config) {
    println!("certified_avoidance_model interval_branch_and_bound_cw");
    println!("certified_avoidance_interval_rounding outward_ulp_next_up_next_down");
    println!("certified_avoidance_dynamics 2d_clohessy_wiltshire_lvlh");
    println!("certified_avoidance_mean_motion_rad_s 0.001100");
    println!("certified_avoidance_horizon_ticks {}", TICKS);
    println!("certified_avoidance_dt_s {:.1}", DT_S as f64);
    println!("certified_avoidance_horizon_s {:.1}", (TICKS - 1) as f64 * DT_S as f64);
    println!("certified_avoidance_clearance_threshold_m {:.3}", cfg.threshold_km * 1000.0);
    println!("certified_avoidance_burn_box_valid {}", if cfg.burn_box_valid { 1 } else { 0 });
    println!("certified_avoidance_burn_grid_min_index {}", cfg.burn_min);
    println!("certified_avoidance_burn_grid_max_index {}", cfg.burn_max);
    println!("certified_avoidance_burn_step_m_s 2.000");
    println!("certified_avoidance_uncertainty_box x=0.300 y=0.300 vx=0.0030 vy=0.0030");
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
        burn_box_valid: !invalid_box && burn_min <= burn_max,
    };

    base_receipts(&cfg);
    if !cfg.burn_box_valid {
        println!("certified_avoidance_plan_found 0");
        println!("certified_avoidance_result rejected");
        std::process::exit(2);
    }

    let coefs = build_coefficients();
    let sr = search_plan(&coefs, &cfg);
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
    let dv_norm_m_s = (dvx_m_s * dvx_m_s + dvy_m_s * dvy_m_s).sqrt();
    println!("certified_avoidance_plan_found 1");
    println!("certified_avoidance_plan_ix {}", sr.plan_ix);
    println!("certified_avoidance_plan_iy {}", sr.plan_iy);
    println!("certified_avoidance_plan_dvx_m_s {:.3}", dvx_m_s);
    println!("certified_avoidance_plan_dvy_m_s {:.3}", dvy_m_s);
    println!("certified_avoidance_plan_dv_norm_m_s {:.3}", dv_norm_m_s);
    println!("certified_avoidance_plan_nominal_min_clearance_m {:.3}", sr.plan_nominal_km * 1000.0);
    println!("certified_avoidance_min_clearance_m {:.3}", sr.plan_clearance_km * 1000.0);
    println!("certified_avoidance_uncertainty_box_certified 1");

    let nom = find_nominal_only_plan(&coefs, &cfg, Some((sr.plan_ix, sr.plan_iy)));
    if nom.found {
        println!("certified_avoidance_nominal_only_burn_ix {}", nom.ix);
        println!("certified_avoidance_nominal_only_burn_iy {}", nom.iy);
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
    println!("certified_avoidance_result ok");
}
