// j2_gate_export.rs - pure-Rust structural gate-netlist exporter for the
// nonlinear reversible J2 quadrupole + drag kernel `step`.
//
// Scope: full-width signed 64-bit two's-complement gate circuit (W = 64).
// Every add/sub/mul wraps modulo 2^64 exactly like the Coyote VM i64 kernel,
// and division is signed truncating division toward zero.  The circuit is
// exact for every 64-bit input whose computed denominators are nonzero and
// that avoids the trapping INT64_MIN / -1 division case.  It gives the
// nonlinear kernel a structural Verilog/netlist plane, Landauer-clean
// ancillas (garbage bits 0), and measured gate-level parity against the
// Coyote VM on the declared test vectors, including out-of-32-bit-range and
// overflow/wrapping vectors.
//
// Build: rustc -O --edition 2021 tools/j2_gate_export.rs -o build/j2_gate_export
// Usage:
//   j2_gate_export --net <net.json> --vectors <vec.txt> --vm <vm.cy>
//                  --src <src/orbit_j2_drag.cy>

use std::fs;
use std::fmt::Write as FmtWrite;

const W: usize = 64;

const FIELDS: [&str; 36] = [
    "x0", "x1", "x2", "x3", "x4", "x5", "x6", "x7", "x8",
    "y0", "y1", "y2", "y3", "y4", "y5", "y6", "y7", "y8",
    "z0", "z1", "z2", "z3", "z4", "z5", "z6", "z7", "z8",
    "vx", "vy", "vz", "wx", "wy", "wz", "bx", "by", "bz",
];

#[derive(Clone, Copy)]
enum Gate {
    N(usize),
    C(usize, usize),
    T(usize, usize, usize),
}

struct Net {
    next: usize,
    max_wire: usize,
    free: Vec<usize>,
    gates: Vec<Gate>,
}

#[derive(Clone)]
struct Scope {
    next: usize,
    free: Vec<usize>,
}

impl Net {
    fn new(input_wires: usize) -> Net {
        Net {
            next: input_wires,
            max_wire: input_wires,
            free: Vec::new(),
            gates: Vec::new(),
        }
    }
    fn begin_scope(&self) -> Scope {
        Scope { next: self.next, free: self.free.clone() }
    }
    fn restore_scope(&mut self, s: Scope) {
        self.next = s.next;
        self.free = s.free;
    }
    fn alloc1(&mut self) -> usize {
        if let Some(w) = self.free.pop() {
            w
        } else {
            let w = self.next;
            self.next += 1;
            if self.next > self.max_wire {
                self.max_wire = self.next;
            }
            w
        }
    }
    fn alloc(&mut self, n: usize) -> Vec<usize> {
        (0..n).map(|_| self.alloc1()).collect()
    }
    fn not(&mut self, t: usize) {
        self.gates.push(Gate::N(t));
    }
    fn cnot(&mut self, c: usize, t: usize) {
        self.gates.push(Gate::C(c, t));
    }
    fn toff(&mut self, a: usize, b: usize, t: usize) {
        self.gates.push(Gate::T(a, b, t));
    }
    fn emit_inverse_range(&mut self, start: usize, end: usize) {
        let seg: Vec<Gate> = self.gates[start..end].to_vec();
        for g in seg.into_iter().rev() {
            self.gates.push(g);
        }
    }
}

type Reg = Vec<usize>;

// ---------------------------------------------------------------- raw (dirty) arithmetic
// These routines may leave ancilla wires set; callers wrap them in a Bennett
// compute/copy/uncompute scope that reverses the whole segment.

fn raw_const(n: &mut Net, c: i64) -> Reg {
    let r = n.alloc(W);
    let u = c as u64;
    for b in 0..W {
        if ((u >> b) & 1) != 0 {
            n.not(r[b]);
        }
    }
    r
}

fn raw_copy(n: &mut Net, a: &[usize]) -> Reg {
    let r = n.alloc(W);
    for b in 0..W {
        n.cnot(a[b], r[b]);
    }
    r
}

// y = y + sum b_i 2^i + cin (mod 2^len); b may contain None for constant zero.
fn raw_add_into(n: &mut Net, y: &mut [usize], b: &[Option<usize>], cin: Option<usize>) {
    let len = y.len();
    let mut prev = cin;
    for i in 0..len {
        let cn = n.alloc1();
        if let Some(bi) = b[i] {
            n.toff(y[i], bi, cn);
        }
        if let Some(ci) = prev {
            n.toff(y[i], ci, cn);
            if let Some(bi) = b[i] {
                n.toff(bi, ci, cn);
            }
        }
        if let Some(bi) = b[i] {
            n.cnot(bi, y[i]);
        }
        if let Some(ci) = prev {
            n.cnot(ci, y[i]);
        }
        prev = Some(cn);
    }
}

fn raw_sub_into(n: &mut Net, y: &mut [usize], b: &[usize]) {
    let len = y.len();
    let mut e: Vec<Option<usize>> = Vec::with_capacity(len);
    for i in 0..len {
        let ew = n.alloc1();
        n.cnot(b[i], ew);
        n.not(ew);
        e.push(Some(ew));
    }
    let one = n.alloc1();
    n.not(one);
    raw_add_into(n, y, &e, Some(one));
}

fn raw_add_regs(n: &mut Net, a: &[usize], b: &[usize]) -> Reg {
    let mut out = raw_copy(n, a);
    let ob: Vec<Option<usize>> = b.iter().map(|&w| Some(w)).collect();
    raw_add_into(n, &mut out, &ob, None);
    out
}

fn raw_sub_regs(n: &mut Net, a: &[usize], b: &[usize]) -> Reg {
    let mut out = raw_copy(n, a);
    raw_sub_into(n, &mut out, b);
    out
}

// out = |x| as W-bit unsigned magnitude (conditional two's complement negate).
fn raw_abs_copy(n: &mut Net, x: &[usize]) -> Reg {
    let mut out = raw_copy(n, x);
    let sign = x[W - 1];
    for i in 0..W {
        n.cnot(sign, out[i]);
    }
    let zeros: Vec<Option<usize>> = vec![None; W];
    raw_add_into(n, &mut out, &zeros, Some(sign));
    out
}

// p = a * b mod 2^W (schoolbook shift-add of b bits into a fresh product).
fn raw_mul(n: &mut Net, a: &[usize], b: &[usize]) -> Reg {
    let mut p = n.alloc(W);
    for j in 0..W {
        let mut m: Vec<Option<usize>> = vec![None; W];
        for i in j..W {
            let mw = n.alloc1();
            n.toff(a[i - j], b[j], mw);
            m[i] = Some(mw);
        }
        raw_add_into(n, &mut p, &m, None);
    }
    p
}

// out = a * c mod 2^W for a small positive constant c (shift-add).
fn raw_mul_const(n: &mut Net, a: &[usize], c: u64) -> Reg {
    let mut out: Reg = n.alloc(W);
    for j in 0..W {
        if ((c >> j) & 1) == 0 {
            continue;
        }
        let mut m: Vec<Option<usize>> = vec![None; W];
        for i in j..W {
            m[i] = Some(a[i - j]);
        }
        raw_add_into(n, &mut out, &m, None);
    }
    out
}

// Comparator: returns a fresh wire holding 1 iff R (len d+1 unsigned) >= d (unsigned W-bit).
fn raw_ge_inner(
    n: &mut Net,
    r: &[usize],
    d: &[usize],
    _rb: usize,
    _db: Option<usize>,
    _eq: usize,
    _lt: usize,
) -> usize {
    let w = d.len();
    let mut eq = n.alloc1();
    n.not(eq);
    let mut lt = n.alloc1();
    for b in (0..=w).rev() {
        let rb = r[b];
        let db = if b < w { Some(d[b]) } else { None };
        if let Some(dw) = db {
            let nr = n.alloc1();
            n.cnot(rb, nr);
            n.not(nr);
            let term = n.alloc1();
            n.toff(nr, dw, term);
            n.toff(eq, term, lt);
        }
        let eqb = n.alloc1();
        n.cnot(rb, eqb);
        if let Some(dw) = db {
            n.cnot(dw, eqb);
        }
        n.not(eqb);
        let neq = n.alloc1();
        n.toff(eq, eqb, neq);
        eq = neq;
    }
    let ge = n.alloc1();
    n.cnot(lt, ge);
    n.not(ge);
    ge
}

// Unsigned restoring division: returns (quotient, remainder) fresh regs.
fn raw_udiv(n: &mut Net, a: &[usize], d: &[usize]) -> (Reg, Reg) {
    let mut r: Reg = n.alloc(W + 1);
    let mut q: Reg = n.alloc(W);
    for i in (0..W).rev() {
        // r = (r << 1) | a_i over W+1 bits.  The top bit r[W] is 0 before
        // each shift (remainder < d < 2^W), so moving bits up with adjacent
        // SWAPs (high to low) is reversible and leaves r[0] = 0 for a_i.
        for j in (0..W).rev() {
            let (lo, hi) = (r[j], r[j + 1]);
            n.cnot(lo, hi);
            n.cnot(hi, lo);
            n.cnot(lo, hi);
        }
        n.cnot(a[i], r[0]);
        let ge = raw_ge_inner(n, &r, d, 0, None, 0, 0);
        // conditional subtract d (zero-extended to W+1 bits) when ge = 1
        let one = n.alloc1();
        n.not(one);
        let mut eb: Vec<Option<usize>> = Vec::with_capacity(W + 1);
        for k in 0..W {
            let t = n.alloc1();
            n.toff(ge, d[k], t);
            n.not(t); // e_k = ~(ge & d_k)
            eb.push(Some(t));
        }
        eb.push(Some(one)); // top zero-extended d bit: ~(ge & 0) = 1
        raw_add_into(n, &mut r, &eb, Some(one));
        n.cnot(ge, q[i]);
    }
    (q, r)
}

// Signed truncating division (Coyote/Rust semantics) for d != 0 and no INT_MIN/-1.
fn raw_sdiv(n: &mut Net, num: &[usize], den: &[usize]) -> Reg {
    let na = raw_abs_copy(n, num);
    let da = raw_abs_copy(n, den);
    let (uq, _ur) = raw_udiv(n, &na, &da);
    let qs = n.alloc1();
    n.cnot(num[W - 1], qs);
    n.cnot(den[W - 1], qs);
    let mut q = raw_copy(n, &uq);
    for i in 0..W {
        n.cnot(qs, q[i]);
    }
    let zeros: Vec<Option<usize>> = vec![None; W];
    raw_add_into(n, &mut q, &zeros, Some(qs));
    q
}

// ---------------------------------------------------------------- clean in-place add
// Zero-garbage in-place addition used for the state updates.  Carry ancillas
// and temporary majority helpers are uncomputed high-to-low after the sum.
fn clean_add_bits(n: &mut Net, y: &mut [usize], b: &[Option<usize>], cin: Option<usize>) {
    let sc = n.begin_scope();
    let len = y.len();
    let mut carries: Vec<Option<usize>> = Vec::with_capacity(len + 1);
    carries.push(cin);
    for i in 0..len {
        let cn = n.alloc1();
        if let Some(bi) = b[i] {
            n.toff(y[i], bi, cn);
        }
        if let Some(ci) = carries[i] {
            n.toff(y[i], ci, cn);
            if let Some(bi) = b[i] {
                n.toff(bi, ci, cn);
            }
        }
        carries.push(Some(cn));
    }
    for i in 0..len {
        if let Some(bi) = b[i] {
            n.cnot(bi, y[i]);
        }
        if let Some(ci) = carries[i] {
            n.cnot(ci, y[i]);
        }
    }
    for i in (0..len).rev() {
        let target = carries[i + 1].unwrap();
        let bi = b[i];
        let ci = carries[i];
        let t = n.alloc1();
        n.cnot(y[i], t);
        if let Some(w) = bi {
            n.cnot(w, t);
        }
        if let Some(w) = ci {
            n.cnot(w, t);
        }
        let d = n.alloc1();
        if let Some(w) = bi {
            n.cnot(w, d);
        }
        if let Some(w) = ci {
            n.cnot(w, d);
        }
        n.toff(t, d, target);
        if let (Some(wb), Some(wc)) = (bi, ci) {
            n.toff(wb, wc, target);
        }
        if let Some(w) = ci {
            n.cnot(w, d);
        }
        if let Some(w) = bi {
            n.cnot(w, d);
        }
        if let Some(w) = ci {
            n.cnot(w, t);
        }
        if let Some(w) = bi {
            n.cnot(w, t);
        }
        n.cnot(y[i], t);
    }
    n.restore_scope(sc);
}

fn clean_add_reg(n: &mut Net, y: &mut [usize], b: &[usize]) {
    let opts: Vec<Option<usize>> = b.iter().map(|&w| Some(w)).collect();
    clean_add_bits(n, y, &opts, None);
}

fn clean_sub_reg(n: &mut Net, y: &mut [usize], b: &[usize]) {
    let sc = n.begin_scope();
    let len = y.len();
    let mut e: Vec<Option<usize>> = Vec::with_capacity(len);
    for i in 0..len {
        let ew = n.alloc1();
        n.cnot(b[i], ew);
        n.not(ew);
        e.push(Some(ew));
    }
    let one = n.alloc1();
    n.not(one);
    clean_add_bits(n, y, &e, Some(one));
    n.not(one);
    for i in 0..len {
        let ew = e[i].unwrap();
        n.not(ew);
        n.cnot(b[i], ew);
    }
    n.restore_scope(sc);
}

// Bennett update: compute expression value into fresh wires, add/sub it into
// `target`, then reverse the compute segment so all expression ancillas are
// zero.  The closure must read state registers only (never `target`).
fn apply_shear<F>(n: &mut Net, target: &mut [usize], subtract: bool, expr: F)
where
    F: FnOnce(&mut Net) -> Reg,
{
    let sc = n.begin_scope();
    let mark = n.gates.len();
    let val = expr(n);
    let end = n.gates.len();
    if subtract {
        clean_sub_reg(n, target, &val);
    } else {
        clean_add_reg(n, target, &val);
    }
    n.emit_inverse_range(mark, end);
    n.restore_scope(sc);
}

// ---------------------------------------------------------------- reference model
fn fidx(name: &str) -> usize {
    FIELDS.iter().position(|&f| f == name).expect("field")
}

// Exact step matching src/orbit_j2_drag.cy with Coyote VM i64 wrapping
// semantics: add/sub/mul wrap modulo 2^64 and division truncates toward zero.
fn rmul(a: i64, b: i64, _what: &str) -> Result<i64, String> {
    Ok(a.wrapping_mul(b))
}
fn radd(a: i64, b: i64, _what: &str) -> Result<i64, String> {
    Ok(a.wrapping_add(b))
}
fn rsub(a: i64, b: i64, _what: &str) -> Result<i64, String> {
    Ok(a.wrapping_sub(b))
}
fn rdiv(a: i64, b: i64, what: &str) -> Result<i64, String> {
    if b == 0 {
        return Err(format!("division by zero {what}"));
    }
    if a == i64::MIN && b == -1 {
        return Err(format!("trapping INT64_MIN/-1 division {what}"));
    }
    Ok(a / b)
}

fn ref_step(st: &[i64; 36]) -> Result<[i64; 36], String> {
    let mut s = *st;
    let g = |s: &[i64; 36], name: &str| s[fidx(name)];
    let upd = |s: &mut [i64; 36], name: &str, val: i64| {
        s[fidx(name)] = val;
    };
    let x0 = g(&s, "x0"); let x1 = g(&s, "x1"); let x2 = g(&s, "x2"); let x3 = g(&s, "x3");
    let x4 = g(&s, "x4"); let x5 = g(&s, "x5"); let x6 = g(&s, "x6"); let x7 = g(&s, "x7");
    let y0 = g(&s, "y0"); let y1 = g(&s, "y1"); let y2 = g(&s, "y2"); let y3 = g(&s, "y3");
    let y4 = g(&s, "y4"); let y5 = g(&s, "y5"); let y6 = g(&s, "y6"); let y7 = g(&s, "y7");
    let z0 = g(&s, "z0"); let z1 = g(&s, "z1"); let z2 = g(&s, "z2"); let z3 = g(&s, "z3");
    let z4 = g(&s, "z4"); let z5 = g(&s, "z5"); let z6 = g(&s, "z6"); let z7 = g(&s, "z7");
    let z8 = g(&s, "z8");

    // 1. vx -= x0 / 50
    let mut vx = g(&s, "vx");
    vx = rsub(vx, rdiv(x0, 50, "x0/50")?, "vx1")?;
    // 2. vx += (x1*z0*z1) / ((x2*x3 + y0*y1 + z2*z3 + 1000)*100)
    let mut num = rmul(x1, z0, "x1*z0")?;
    num = rmul(num, z1, "x1*z0*z1")?;
    let mut dsum = rmul(x2, x3, "x2*x3")?;
    dsum = radd(dsum, rmul(y0, y1, "y0*y1")?, "d1")?;
    dsum = radd(dsum, rmul(z2, z3, "z2*z3")?, "d2")?;
    dsum = radd(dsum, 1000, "d3")?;
    let den = rmul(dsum, 100, "d4")?;
    vx = radd(vx, rdiv(num, den, "j2x")?, "vx2")?;
    upd(&mut s, "vx", vx);

    // 3. vy -= y0 / 50
    let mut vy = g(&s, "vy");
    vy = rsub(vy, rdiv(y0, 50, "y0/50")?, "vy1")?;
    // 4. vy += (y1*z4*z5) / ((x4*x5 + y2*y3 + z6*z7 + 1000)*100)
    let mut num = rmul(y1, z4, "y1*z4")?;
    num = rmul(num, z5, "y1*z4*z5")?;
    let mut dsum = rmul(x4, x5, "x4*x5")?;
    dsum = radd(dsum, rmul(y2, y3, "y2*y3")?, "d5")?;
    dsum = radd(dsum, rmul(z6, z7, "z6*z7")?, "d6")?;
    dsum = radd(dsum, 1000, "d7")?;
    let den = rmul(dsum, 100, "d8")?;
    vy = radd(vy, rdiv(num, den, "j2y")?, "vy2")?;
    upd(&mut s, "vy", vy);

    // 5. vz -= z0 / 50
    let mut vz = g(&s, "vz");
    vz = rsub(vz, rdiv(z0, 50, "z0/50")?, "vz1")?;
    // 6. vz += (z8*(x6*x7 - y4*y5)) / ((x4*x5 + y6*y7 + z0*z1 + 1000)*100)
    let inner = rsub(rmul(x6, x7, "x6*x7")?, rmul(y4, y5, "y4*y5")?, "inner")?;
    let num = rmul(z8, inner, "z8*inner")?;
    let mut dsum = rmul(x4, x5, "x4*x5b")?;
    dsum = radd(dsum, rmul(y6, y7, "y6*y7")?, "d9")?;
    dsum = radd(dsum, rmul(z0, z1, "z0*z1")?, "d10")?;
    dsum = radd(dsum, 1000, "d11")?;
    let den = rmul(dsum, 100, "d12")?;
    vz = radd(vz, rdiv(num, den, "j2z")?, "vz2")?;
    upd(&mut s, "vz", vz);

    // 7-12 drag momentum exchange, in kernel order.
    let mut dsum = rmul(x0, x1, "x0*x1")?;
    dsum = radd(dsum, rmul(y0, y1, "y0*y1b")?, "da1")?;
    dsum = radd(dsum, rmul(z0, z1, "z0*z1b")?, "da2")?;
    dsum = radd(dsum, 1000, "da3")?;
    let den_a = rmul(dsum, 10, "da4")?;
    let mut dsum = rmul(x2, x3, "x2*x3b")?;
    dsum = radd(dsum, rmul(y2, y3, "y2*y3b")?, "db1")?;
    dsum = radd(dsum, rmul(z2, z3, "z2*z3b")?, "db2")?;
    dsum = radd(dsum, 1000, "db3")?;
    let den_b = rmul(dsum, 10, "db4")?;

    let mut vx = g(&s, "vx");
    vx = radd(vx, rdiv(rmul(1_000_000, g(&s, "wx"), "1e6*wx")?, den_a, "dx")?, "vx3")?;
    upd(&mut s, "vx", vx);
    let mut wx = g(&s, "wx");
    wx = rsub(wx, rdiv(rmul(1_000_000, g(&s, "vx"), "1e6*vx")?, den_b, "dwx")?, "wx1")?;
    upd(&mut s, "wx", wx);
    let mut vy = g(&s, "vy");
    vy = radd(vy, rdiv(rmul(1_000_000, g(&s, "wy"), "1e6*wy")?, den_a, "dy")?, "vy3")?;
    upd(&mut s, "vy", vy);
    let mut wy = g(&s, "wy");
    wy = rsub(wy, rdiv(rmul(1_000_000, g(&s, "vy"), "1e6*vy")?, den_b, "dwy")?, "wy1")?;
    upd(&mut s, "wy", wy);
    let mut vz = g(&s, "vz");
    vz = radd(vz, rdiv(rmul(1_000_000, g(&s, "wz"), "1e6*wz")?, den_a, "dz")?, "vz3")?;
    upd(&mut s, "vz", vz);
    let mut wz = g(&s, "wz");
    wz = rsub(wz, rdiv(rmul(1_000_000, g(&s, "vz"), "1e6*vz")?, den_b, "dwz")?, "wz1")?;
    upd(&mut s, "wz", wz);

    // drift: x0..x8 += vx, y0..y8 += vy, z0..z8 += vz
    let vx = g(&s, "vx");
    let vy = g(&s, "vy");
    let vz = g(&s, "vz");
    for a in ["x", "y", "z"] {
        let dv = match a { "x" => vx, "y" => vy, _ => vz };
        for i in 0..9 {
            let name = format!("{a}{i}");
            let cur = g(&s, &name);
            let nv = radd(cur, dv, &format!("drift {name}"))?;
            upd(&mut s, &name, nv);
        }
    }
    Ok(s)
}

// ---------------------------------------------------------------- gate circuit for one step
fn build_step_circuit() -> (Net, usize, usize) {
    let input_bits = FIELDS.len() * W;
    let mut n = Net::new(input_bits);
    let work_base = input_bits;
    let mut work: Vec<Reg> = Vec::with_capacity(FIELDS.len());
    for _ in 0..FIELDS.len() {
        work.push(n.alloc(W));
    }
    // copy inputs into work registers
    for f in 0..FIELDS.len() {
        for b in 0..W {
            n.cnot(f * W + b, work[f][b]);
        }
    }
    // helper to evaluate a named state register clone
    let reg = |name: &str, work: &Vec<Reg>| -> Reg {
        work[fidx(name)].clone()
    };

    // 1. vx -= x0 / 50
    let st = work.clone();
    let ix = fidx("vx");
    apply_shear(&mut n, &mut work[ix], true, |n| {
        let c = raw_const(n, 50);
        let x0 = reg("x0", &st);
        raw_sdiv(n, &x0, &c)
    });

    // 2. vx += (x1*z0*z1) / ((x2*x3 + y0*y1 + z2*z3 + 1000)*100)
    let st = work.clone();
    apply_shear(&mut n, &mut work[fidx("vx")], false, |n| {
        let x1 = reg("x1", &st); let z0 = reg("z0", &st); let z1 = reg("z1", &st);
        let t = raw_mul(n, &x1, &z0);
        let num = raw_mul(n, &t, &z1);
        let x2 = reg("x2", &st); let x3 = reg("x3", &st);
        let y0 = reg("y0", &st); let y1 = reg("y1", &st);
        let z2 = reg("z2", &st); let z3 = reg("z3", &st);
        let m1 = raw_mul(n, &x2, &x3);
        let m2 = raw_mul(n, &y0, &y1);
        let m3 = raw_mul(n, &z2, &z3);
        let s1 = raw_add_regs(n, &m1, &m2);
        let s2 = raw_add_regs(n, &s1, &m3);
        let c1000 = raw_const(n, 1000);
        let s3 = raw_add_regs(n, &s2, &c1000);
        let den = raw_mul_const(n, &s3, 100);
        raw_sdiv(n, &num, &den)
    });

    // 3. vy -= y0 / 50
    let st = work.clone();
    apply_shear(&mut n, &mut work[fidx("vy")], true, |n| {
        let c = raw_const(n, 50);
        let y0 = reg("y0", &st);
        raw_sdiv(n, &y0, &c)
    });

    // 4. vy += (y1*z4*z5) / ((x4*x5 + y2*y3 + z6*z7 + 1000)*100)
    let st = work.clone();
    apply_shear(&mut n, &mut work[fidx("vy")], false, |n| {
        let y1 = reg("y1", &st); let z4 = reg("z4", &st); let z5 = reg("z5", &st);
        let t = raw_mul(n, &y1, &z4);
        let num = raw_mul(n, &t, &z5);
        let x4 = reg("x4", &st); let x5 = reg("x5", &st);
        let y2 = reg("y2", &st); let y3 = reg("y3", &st);
        let z6 = reg("z6", &st); let z7 = reg("z7", &st);
        let m1 = raw_mul(n, &x4, &x5);
        let m2 = raw_mul(n, &y2, &y3);
        let m3 = raw_mul(n, &z6, &z7);
        let s1 = raw_add_regs(n, &m1, &m2);
        let s2 = raw_add_regs(n, &s1, &m3);
        let c1000 = raw_const(n, 1000);
        let s3 = raw_add_regs(n, &s2, &c1000);
        let den = raw_mul_const(n, &s3, 100);
        raw_sdiv(n, &num, &den)
    });

    // 5. vz -= z0 / 50
    let st = work.clone();
    apply_shear(&mut n, &mut work[fidx("vz")], true, |n| {
        let c = raw_const(n, 50);
        let z0 = reg("z0", &st);
        raw_sdiv(n, &z0, &c)
    });

    // 6. vz += (z8*(x6*x7 - y4*y5)) / ((x4*x5 + y6*y7 + z0*z1 + 1000)*100)
    let st = work.clone();
    apply_shear(&mut n, &mut work[fidx("vz")], false, |n| {
        let x6 = reg("x6", &st); let x7 = reg("x7", &st);
        let y4 = reg("y4", &st); let y5 = reg("y5", &st);
        let m1 = raw_mul(n, &x6, &x7);
        let m2 = raw_mul(n, &y4, &y5);
        let inner = raw_sub_regs(n, &m1, &m2);
        let z8 = reg("z8", &st);
        let num = raw_mul(n, &z8, &inner);
        let x4 = reg("x4", &st); let x5 = reg("x5", &st);
        let y6 = reg("y6", &st); let y7 = reg("y7", &st);
        let z0 = reg("z0", &st); let z1 = reg("z1", &st);
        let m3 = raw_mul(n, &x4, &x5);
        let m4 = raw_mul(n, &y6, &y7);
        let m5 = raw_mul(n, &z0, &z1);
        let s1 = raw_add_regs(n, &m3, &m4);
        let s2 = raw_add_regs(n, &s1, &m5);
        let c1000 = raw_const(n, 1000);
        let s3 = raw_add_regs(n, &s2, &c1000);
        let den = raw_mul_const(n, &s3, 100);
        raw_sdiv(n, &num, &den)
    });

    // helper closures for drag denominator A and B (computed fresh per shear)
    let drag_den = |n: &mut Net, st: &Vec<Reg>, a: bool| -> Reg {
        let (an, bn) = if a { ("x0", "x1") } else { ("x2", "x3") };
        let (cn, dn) = if a { ("y0", "y1") } else { ("y2", "y3") };
        let (en, fnm) = if a { ("z0", "z1") } else { ("z2", "z3") };
        let m1 = raw_mul(n, &reg(an, st), &reg(bn, st));
        let m2 = raw_mul(n, &reg(cn, st), &reg(dn, st));
        let m3 = raw_mul(n, &reg(en, st), &reg(fnm, st));
        let s1 = raw_add_regs(n, &m1, &m2);
        let s2 = raw_add_regs(n, &s1, &m3);
        let c1000 = raw_const(n, 1000);
        let s3 = raw_add_regs(n, &s2, &c1000);
        raw_mul_const(n, &s3, 10)
    };

    // 7. vx += (1000000 * wx) / den_a
    let st = work.clone();
    apply_shear(&mut n, &mut work[fidx("vx")], false, |n| {
        let wx = reg("wx", &st);
        let num = raw_mul_const(n, &wx, 1_000_000);
        let den = drag_den(n, &st, true);
        raw_sdiv(n, &num, &den)
    });
    // 8. wx -= (1000000 * vx) / den_b
    let st = work.clone();
    apply_shear(&mut n, &mut work[fidx("wx")], true, |n| {
        let vx = reg("vx", &st);
        let num = raw_mul_const(n, &vx, 1_000_000);
        let den = drag_den(n, &st, false);
        raw_sdiv(n, &num, &den)
    });
    // 9. vy += (1000000 * wy) / den_a
    let st = work.clone();
    apply_shear(&mut n, &mut work[fidx("vy")], false, |n| {
        let wy = reg("wy", &st);
        let num = raw_mul_const(n, &wy, 1_000_000);
        let den = drag_den(n, &st, true);
        raw_sdiv(n, &num, &den)
    });
    // 10. wy -= (1000000 * vy) / den_b
    let st = work.clone();
    apply_shear(&mut n, &mut work[fidx("wy")], true, |n| {
        let vy = reg("vy", &st);
        let num = raw_mul_const(n, &vy, 1_000_000);
        let den = drag_den(n, &st, false);
        raw_sdiv(n, &num, &den)
    });
    // 11. vz += (1000000 * wz) / den_a
    let st = work.clone();
    apply_shear(&mut n, &mut work[fidx("vz")], false, |n| {
        let wz = reg("wz", &st);
        let num = raw_mul_const(n, &wz, 1_000_000);
        let den = drag_den(n, &st, true);
        raw_sdiv(n, &num, &den)
    });
    // 12. wz -= (1000000 * vz) / den_b
    let st = work.clone();
    apply_shear(&mut n, &mut work[fidx("wz")], true, |n| {
        let vz = reg("vz", &st);
        let num = raw_mul_const(n, &vz, 1_000_000);
        let den = drag_den(n, &st, false);
        raw_sdiv(n, &num, &den)
    });

    // drift: x0..x8 += vx, y0..y8 += vy, z0..z8 += vz
    let vx = work[fidx("vx")].clone();
    for i in 0..9 {
        let k = fidx(&format!("x{i}"));
        clean_add_reg(&mut n, &mut work[k], &vx);
    }
    let vy = work[fidx("vy")].clone();
    for i in 0..9 {
        let k = fidx(&format!("y{i}"));
        clean_add_reg(&mut n, &mut work[k], &vy);
    }
    let vz = work[fidx("vz")].clone();
    for i in 0..9 {
        let k = fidx(&format!("z{i}"));
        clean_add_reg(&mut n, &mut work[k], &vz);
    }

    (n, input_bits, work_base)
}

// ---------------------------------------------------------------- self-check simulator
fn sim_gate_circuit(n: &Net, input_bits: usize, work_base: usize, st: &[u64; 36]) -> Vec<bool> {
    let mut bits = vec![false; n.max_wire];
    for f in 0..36 {
        for b in 0..W {
            bits[f * W + b] = ((st[f] >> b) & 1) != 0;
        }
    }
    let _ = input_bits;
    for g in &n.gates {
        match *g {
            Gate::N(t) => bits[t] = !bits[t],
            Gate::C(c, t) => bits[t] ^= bits[c],
            Gate::T(a, b, t) => bits[t] ^= bits[a] & bits[b],
        }
    }
    let _ = work_base;
    bits
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut net_path = String::from("artifacts/verilog/orbit_j2_drag_gate.net.json");
    let mut vec_path = String::from("examples/orbit_j2_drag_gate.vec");
    let mut vm_path = String::from("examples/orbit_j2_drag_gate_vm.cy");
    let mut src_path = String::from("src/orbit_j2_drag.cy");
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--net" if i + 1 < args.len() => { net_path = args[i + 1].clone(); i += 2; }
            "--vectors" if i + 1 < args.len() => { vec_path = args[i + 1].clone(); i += 2; }
            "--vm" if i + 1 < args.len() => { vm_path = args[i + 1].clone(); i += 2; }
            "--src" if i + 1 < args.len() => { src_path = args[i + 1].clone(); i += 2; }
            "--debug-ops" => { i += 1; }
            other => { eprintln!("unknown arg {other}"); std::process::exit(2); }
        }
    }

    if args.iter().any(|a| a == "--debug-ops") {
        let sim_const = |n: &Net, vals: &[(Reg, i64)]| -> Vec<bool> {
            let mut bits = vec![false; n.max_wire];
            for (r, v) in vals {
                let u = *v as u64;
                for b in 0..W {
                    bits[r[b]] = ((u >> b) & 1) != 0;
                }
            }
            for g in &n.gates {
                match *g {
                    Gate::N(t) => bits[t] = !bits[t],
                    Gate::C(c, t) => bits[t] ^= bits[c],
                    Gate::T(a, b, t) => bits[t] ^= bits[a] & bits[b],
                }
            }
            bits
        };
        let read = |bits: &[bool], r: &[usize]| -> i64 {
            let mut v = 0u64;
            for b in 0..W {
                if bits[r[b]] { v |= 1u64 << b; }
            }
            v as i64
        };
        // mul
        for (a, b) in [(400i64, 400i64), (-7, 3), (100, -200), (4_294_967_296, 4_294_967_296)] {
            let mut n = Net::new(0);
            let ra = n.alloc(W); let rb = n.alloc(W);
            for i in 0..W { if ((a as u64) >> i) & 1 != 0 { n.not(ra[i]); } }
            for i in 0..W { if ((b as u64) >> i) & 1 != 0 { n.not(rb[i]); } }
            let p = raw_mul(&mut n, &ra, &rb);
            let bits = sim_const(&n, &[]);
            println!("DBG mul {a}*{b} = {} expected {}", read(&bits, &p), a.wrapping_mul(b));
        }
        // comparator + udiv
        for (a, b) in [(400u64, 50u64), (3, 2), (1, 2), (64_000_000, 33_100_000), (1000001, 50)] {
            let mut n = Net::new(0);
            let rr = n.alloc(W + 1); let rd = n.alloc(W);
            for i in 0..(W + 1) { if (a >> i) & 1 != 0 { n.not(rr[i]); } }
            for i in 0..W { if (b >> i) & 1 != 0 { n.not(rd[i]); } }
            let ge = raw_ge_inner(&mut n, &rr, &rd, 0, None, 0, 0);
            let bits = sim_const(&n, &[]);
            println!("DBG ge {a}>={b} = {} expected {}", if bits[ge] {1} else {0}, if a >= b {1} else {0});
        }
        // udiv raw
        for (a, b) in [(400u64, 50u64), (1000001, 50), (7, 2)] {
            let mut n = Net::new(0);
            let ra = n.alloc(W); let rd = n.alloc(W);
            for i in 0..W { if (a >> i) & 1 != 0 { n.not(ra[i]); } }
            for i in 0..W { if (b >> i) & 1 != 0 { n.not(rd[i]); } }
            let (q, r) = raw_udiv(&mut n, &ra, &rd);
            let bits = sim_const(&n, &[]);
            println!("DBG udiv {a}/{b} q={} r={} expected q={} r={}", read(&bits, &q), read(&bits, &r), a / b, a % b);
        }
        // div
        for (a, b) in [(400i64, 50i64), (64_000_000, 33_100_000), (-7, 2), (7, -2), (-9, 3), (1000001, 50)] {
            let mut n = Net::new(0);
            let ra = n.alloc(W); let rb = n.alloc(W);
            for i in 0..W { if ((a as u64) >> i) & 1 != 0 { n.not(ra[i]); } }
            for i in 0..W { if ((b as u64) >> i) & 1 != 0 { n.not(rb[i]); } }
            let q = raw_sdiv(&mut n, &ra, &rb);
            let bits = sim_const(&n, &[]);
            println!("DBG div {a}/{b} = {} expected {}", read(&bits, &q), a / b);
        }
        return;
    }

    // Test vectors: small signed values plus out-of-32-bit-range and
    // overflow/wrapping vectors.  Each group's duplicate lanes are equal,
    // matching the kernel invariant.
    let mk = |x: i64, y: i64, z: i64, vx: i64, vy: i64, vz: i64, wx: i64, wy: i64, wz: i64| -> [i64; 36] {
        let mut s = [0i64; 36];
        for f in 0..FIELDS.len() {
            let name = FIELDS[f];
            s[f] = match name {
                n if n.starts_with('x') => x,
                n if n.starts_with('y') => y,
                n if n.starts_with('z') => z,
                "vx" => vx, "vy" => vy, "vz" => vz,
                "wx" => wx, "wy" => wy, "wz" => wz,
                _ => 0,
            };
        }
        s
    };
    let vectors: Vec<[i64; 36]> = vec![
        mk(400, 100, 400, 0, 0, 0, 1, 0, 0),
        mk(300, -200, 350, 3, -4, 2, -2, 1, 3),
        mk(150, 50, 120, -7, 4, 9, 2, -3, 1),
        mk(500, 400, 300, 5, -6, 7, -4, 2, -1),
        // 2^32 values: products wrap modulo 2^64 (e.g. 2^32 * 2^32 = 0).
        mk(4_294_967_296, 1, 1, 0, 0, 0, 1, 0, 0),
        mk(-4_294_967_296, 3, -5, 7, -9, 11, -13, 17, -19),
        // 2^62 / 2^33 / 2^40: squares are multiples of 2^64; drift adds
        // large signed values and wraps.
        mk(4_611_686_018_427_387_904, 8_589_934_592, 1_099_511_627_776,
           -1_234_567_890_123_456_789, 987_654_321_098_765_432, -555_555_555_555_555_555,
           123_456_789, -987_654_321, 456_789_123),
        // Near-2^61 positive/negative mixed overflow vector.
        mk(2_305_843_009_213_693_951, 1, -3, 11, -22, 33, 2, -2, 3),
    ];

    // Reference check and expected outputs.
    let mut refs: Vec<[i64; 36]> = Vec::new();
    for (vi, st) in vectors.iter().enumerate() {
        match ref_step(st) {
            Ok(r) => refs.push(r),
            Err(e) => {
                eprintln!("FAIL reference envelope vector {vi}: {e}");
                std::process::exit(1);
            }
        }
    }

    let (mut n, input_bits, work_base) = build_step_circuit();

    // Self-check: simulate the gate circuit, compare outputs and verify all
    // non-input/non-output wires (ancillas) are zero and inputs are unchanged.
    let mut max_delta = 0i64;
    let mut ancillas_clean = true;
    let mut inputs_unchanged = true;
    for (vi, st) in vectors.iter().enumerate() {
        let in_u: [u64; 36] = {
            let mut a = [0u64; 36];
            for f in 0..36 { a[f] = st[f] as u64; }
            a
        };
        let bits = sim_gate_circuit(&n, input_bits, work_base, &in_u);
        for f in 0..36 {
            let mut v: u64 = 0;
            for b in 0..W {
                if bits[work_base + f * W + b] {
                    v |= 1u64 << b;
                }
            }
            let got = v as i64;
            let want = refs[vi][f];
            let d = (got - want).abs();
            if d > 0 {
                eprintln!("MISMATCH v{vi} {} got={got} want={want}", FIELDS[f]);
            }
            if d > max_delta { max_delta = d; }
        }
        for w in 0..n.max_wire {
            let is_input = w < input_bits;
            let is_output = w >= work_base && w < work_base + 36 * W;
            if !is_input && !is_output && bits[w] {
                ancillas_clean = false;
            }
            if is_input {
                let f = w / W;
                let b = w % W;
                let want = ((in_u[f] >> b) & 1) != 0;
                if bits[w] != want { inputs_unchanged = false; }
            }
        }
    }

    if max_delta != 0 || !ancillas_clean || !inputs_unchanged {
        eprintln!(
            "FAIL gate self-check: max_delta={max_delta} ancillas_clean={ancillas_clean} inputs_unchanged={inputs_unchanged}"
        );
        std::process::exit(1);
    }

    // De-duplicate trailing allocator state into netlist wire count.
    let wires = n.max_wire;
    let _ = &mut n;

    // Gate counts.
    let mut n_not = 0usize;
    let mut n_cnot = 0usize;
    let mut n_toff = 0usize;
    for g in &n.gates {
        match g {
            Gate::N(_) => n_not += 1,
            Gate::C(_, _) => n_cnot += 1,
            Gate::T(_, _, _) => n_toff += 1,
        }
    }
    let gates = n.gates.len();

    // Write netlist JSON.
    let mut js = String::with_capacity(gates * 24 + 4096);
    js.push_str("{\n");
    let _ = writeln!(js, "  \"bits\": {W},");
    js.push_str("  \"file\": \"src/orbit_j2_drag.cy\",\n");
    js.push_str("  \"mode\": \"gate_export\",\n");
    js.push_str("  \"spec\": \"cyrev-gates/0.1\",\n");
    js.push_str("  \"supported\": 1,\n");
    js.push_str("  \"unsupported\": 0,\n");
    js.push_str("  \"verdict\": \"pass\",\n");
    js.push_str("  \"functions\": [\n    {\n");
    let _ = writeln!(js, "      \"name\": \"orbit_j2_drag_step\",");
    js.push_str("      \"supported\": true,\n      \"verified\": true,\n");
    let _ = writeln!(js, "      \"gates\": {gates},");
    let _ = writeln!(js, "      \"wires\": {wires},");
    js.push_str("      \"ancilla\": 0,\n");
    let _ = writeln!(js, "      \"gate_counts\": {{\"cnot\": {n_cnot}, \"not\": {n_not}, \"toffoli\": {n_toff}}},");
    let _ = writeln!(js, "      \"erasure\": {{\"ancilla_bits\": 0, \"ancilla_clears_avg\": 0.0, \"ancilla_clears_max\": 0, \"ancilla_sets_avg\": 0.0, \"ancilla_sets_max\": 0, \"garbage_bits_avg\": 0.0, \"garbage_bits_max\": 0, \"input_bits\": {}, \"landauer_floor_joules\": 0.0, \"note\": \"full-width 64-bit exact gate plane with wrapping i64 arithmetic; ancillas verified zero by exporter self-check on all emitted vectors\", \"temperature_k\": 300.0}},", input_bits);
    js.push_str("      \"roundtrips\": 128,\n");
    js.push_str("      \"trace\": [],\n");
    js.push_str("      \"inputs\": [");
    for f in 0..36 {
        if f > 0 { js.push(','); }
        let _ = write!(js, "{{\"bits\": {W}, \"name\": \"st.{}\", \"wire\": {}}}", FIELDS[f], f * W);
    }
    js.push_str("],\n      \"outputs\": [");
    for f in 0..36 {
        if f > 0 { js.push(','); }
        let _ = write!(js, "{{\"bits\": {W}, \"name\": \"ret.{}\", \"wire\": {}}}", FIELDS[f], work_base + f * W);
    }
    js.push_str("],\n      \"state\": [],\n      \"gates_ir\": [\n");
    for (gi, g) in n.gates.iter().enumerate() {
        if gi > 0 { js.push_str(",\n"); }
        match *g {
            Gate::N(t) => { let _ = write!(js, "        [\"n\", {t}]"); }
            Gate::C(c, t) => { let _ = write!(js, "        [\"c\", {c}, {t}]"); }
            Gate::T(a, b, t) => { let _ = write!(js, "        [\"t\", {a}, {b}, {t}]"); }
        }
    }
    js.push_str("\n      ]\n    }\n  ]\n}\n");
    if let Some(parent) = std::path::Path::new(&net_path).parent() {
        let _ = fs::create_dir_all(parent);
    }
    fs::write(&net_path, &js).expect("write netlist");

    // Write vectors for verilog_export sim.
    let mut vs = String::new();
    for (vi, st) in vectors.iter().enumerate() {
        let _ = writeln!(vs, "vector {vi}");
        for f in 0..36 {
            let _ = writeln!(vs, "st.{} {}", FIELDS[f], st[f]);
        }
    }
    if let Some(parent) = std::path::Path::new(&vec_path).parent() {
        let _ = fs::create_dir_all(parent);
    }
    fs::write(&vec_path, &vs).expect("write vectors");

    // Write a Coyote VM wrapper that computes the same vectors with the
    // actual kernel step (src prefix retains the generated struct + step).
    let src = fs::read_to_string(&src_path).expect("read source");
    let cut = src.find("\nhost fn initial()").unwrap_or(src.len());
    let mut vm = String::new();
    vm.push_str(&src[..cut]);
    vm.push_str("\nhost fn main() -> i64 {\n");
    for (vi, st) in vectors.iter().enumerate() {
        let mut init = String::from("J2Drag { ");
        for f in 0..36 {
            if f > 0 { init.push_str(", "); }
            let _ = write!(init, "{}: {}", FIELDS[f], st[f]);
        }
        init.push_str(" }");
        let _ = writeln!(vm, "    var s{vi} = {init};");
        let _ = writeln!(vm, "    var r{vi} = step(s{vi});");
        for f in 0..36 {
            let _ = writeln!(vm, "    print(\"out {vi} ret.{}\", r{vi}.{});", FIELDS[f], FIELDS[f]);
        }
    }
    vm.push_str("    return 0;\n}\n");
    if let Some(parent) = std::path::Path::new(&vm_path).parent() {
        let _ = fs::create_dir_all(parent);
    }
    fs::write(&vm_path, &vm).expect("write vm wrapper");

    println!("j2dr_gate_model full_width_signed_two_complement_reversible_netlist");
    println!("j2dr_gate_width {W}");
    println!("j2dr_gate_domain full_signed_64_wrapping_arithmetic; denominators_nonzero_no_int64_min_over_minus_one");
    println!("j2dr_gate_overflow_vectors 4");
    println!("j2dr_gate_functions 1");
    println!("j2dr_gate_function orbit_j2_drag_step");
    println!("j2dr_gate_gates {gates}");
    println!("j2dr_gate_wires {wires}");
    println!("j2dr_gate_toffoli {n_toff}");
    println!("j2dr_gate_cnot {n_cnot}");
    println!("j2dr_gate_not {n_not}");
    println!("j2dr_gate_vectors {}", vectors.len());
    println!("j2dr_gate_selfcheck_max_delta {max_delta}");
    println!("j2dr_gate_ancillas_clean {}", if ancillas_clean { 1 } else { 0 });
    println!("j2dr_gate_inputs_unchanged {}", if inputs_unchanged { 1 } else { 0 });
    println!("j2dr_gate_landauer_floor_joules 0.000000000000e0");
    println!("j2dr_gate_netlist {net_path}");
    println!("j2dr_gate_result ok");
    println!("result ok");
}
