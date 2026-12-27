// certified_fe.rs - certified 2D Foster-Estes disk collision probability.
//
// This tool uses only integer and exact rational arithmetic. It has no
// floating-point types anywhere. Decimal input strings are parsed exactly
// into rationals. The 2D Gaussian disk integral is evaluated by an exact
// power-series expansion of exp(-h(x,y)), where h is the positive-definite
// quadratic encounter-plane form. Every h^k is a polynomial; its integral
// over the disk x^2 + y^2 <= R^2 is evaluated with exact polynomial disk
// moments, so the pi factor cancels the Gaussian normalisation. The only
// irrational operation is sqrt(det), which is enclosed by an outward-rounded
// dyadic rational interval. The Taylor remainder for exp on h >= 0 is bounded
// rigorously by H^(K+1)/(K+1)! with an explicit disk bound H >= sup h.
//
// Build: rustc -O --edition 2021 tools/certified_fe.rs -o build/certified_fe

use std::cmp::Ordering;
use std::collections::BTreeMap;

const BASE: u64 = 1_000_000_000;

#[derive(Clone, Debug, Eq, PartialEq)]
struct Big {
    neg: bool,
    mag: Vec<u32>, // little-endian base 1e9, no trailing zeros, zero = empty
}

fn trim_mag(v: &mut Vec<u32>) {
    while let Some(&0) = v.last() {
        v.pop();
    }
}

fn mag_from_u128(mut x: u128) -> Vec<u32> {
    let mut out = Vec::new();
    while x > 0 {
        out.push((x % BASE as u128) as u32);
        x /= BASE as u128;
    }
    out
}

fn cmp_mag(a: &[u32], b: &[u32]) -> Ordering {
    if a.len() != b.len() {
        return a.len().cmp(&b.len());
    }
    for i in (0..a.len()).rev() {
        if a[i] != b[i] {
            return a[i].cmp(&b[i]);
        }
    }
    Ordering::Equal
}

fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n + 1);
    let mut carry: u64 = 0;
    for i in 0..n {
        let x = *a.get(i).unwrap_or(&0) as u64;
        let y = *b.get(i).unwrap_or(&0) as u64;
        let s = x + y + carry;
        out.push((s % BASE) as u32);
        carry = s / BASE;
    }
    if carry > 0 {
        out.push(carry as u32);
    }
    trim_mag(&mut out);
    out
}

fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    // requires a >= b
    let mut out = Vec::with_capacity(a.len());
    let mut borrow: i64 = 0;
    for i in 0..a.len() {
        let x = a[i] as i64;
        let y = *b.get(i).unwrap_or(&0) as i64;
        let mut d = x - y - borrow;
        if d < 0 {
            d += BASE as i64;
            borrow = 1;
        } else {
            borrow = 0;
        }
        out.push(d as u32);
    }
    assert_eq!(borrow, 0);
    trim_mag(&mut out);
    out
}

fn mul_mag_small(a: &[u32], m: u64) -> Vec<u32> {
    let mut out = Vec::with_capacity(a.len() + 2);
    let mut carry: u128 = 0;
    for &x in a {
        let cur = x as u128 * m as u128 + carry;
        out.push((cur % BASE as u128) as u32);
        carry = cur / BASE as u128;
    }
    while carry > 0 {
        out.push((carry % BASE as u128) as u32);
        carry /= BASE as u128;
    }
    trim_mag(&mut out);
    out
}

fn mul_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u32; a.len() + b.len()];
    for i in 0..a.len() {
        let mut carry: u128 = 0;
        let ai = a[i] as u128;
        for j in 0..b.len() {
            let cur = out[i + j] as u128 + ai * b[j] as u128 + carry;
            out[i + j] = (cur % BASE as u128) as u32;
            carry = cur / BASE as u128;
        }
        let mut k = i + b.len();
        while carry > 0 {
            let cur = out[k] as u128 + carry;
            out[k] = (cur % BASE as u128) as u32;
            carry = cur / BASE as u128;
            k += 1;
        }
    }
    trim_mag(&mut out);
    out
}

fn div_rem_mag(a: &[u32], b: &[u32]) -> (Vec<u32>, Vec<u32>) {
    assert!(!b.is_empty(), "division by zero");
    if cmp_mag(a, b) == Ordering::Less {
        return (Vec::new(), a.to_vec());
    }
    let mut q = vec![0u32; a.len()];
    let mut r: Vec<u32> = Vec::new();
    for i in (0..a.len()).rev() {
        r.insert(0, a[i]);
        trim_mag(&mut r);
        if cmp_mag(&r, b) == Ordering::Less {
            q[i] = 0;
            continue;
        }
        // Binary search the exact quotient digit in [0, BASE-1].
        let mut lo: u64 = 0;
        let mut hi: u64 = BASE - 1;
        while lo < hi {
            let mid = (lo + hi + 1) / 2;
            let prod = mul_mag_small(b, mid);
            if cmp_mag(&prod, &r) != Ordering::Greater {
                lo = mid;
            } else {
                hi = mid - 1;
            }
        }
        let est = lo;
        let prod = mul_mag_small(b, est);
        q[i] = est as u32;
        if !prod.is_empty() {
            r = sub_mag(&r, &prod);
        }
    }
    trim_mag(&mut q);
    trim_mag(&mut r);
    (q, r)
}

fn gcd_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    trim_mag(&mut x);
    trim_mag(&mut y);
    while !y.is_empty() {
        let (_, r) = div_rem_mag(&x, &y);
        x = y;
        y = r;
    }
    x
}

impl Big {
    fn zero() -> Big {
        Big { neg: false, mag: Vec::new() }
    }
    fn one() -> Big {
        Big { neg: false, mag: vec![1] }
    }
    fn from_u64(x: u64) -> Big {
        Big { neg: false, mag: mag_from_u128(x as u128) }
    }
    fn from_i64(x: i64) -> Big {
        if x == 0 {
            Big::zero()
        } else if x < 0 {
            Big { neg: true, mag: mag_from_u128((-(x as i128)) as u128) }
        } else {
            Big { neg: false, mag: mag_from_u128(x as u128) }
        }
    }
    #[allow(dead_code)]
    fn from_u128(x: u128) -> Big {
        Big { neg: false, mag: mag_from_u128(x) }
    }
    fn is_zero(&self) -> bool {
        self.mag.is_empty()
    }
    fn is_neg(&self) -> bool {
        self.neg && !self.mag.is_empty()
    }
    fn abs(&self) -> Big {
        Big { neg: false, mag: self.mag.clone() }
    }
    fn negated(&self) -> Big {
        if self.is_zero() {
            Big::zero()
        } else {
            Big { neg: !self.neg, mag: self.mag.clone() }
        }
    }
    fn cmp_big(&self, o: &Big) -> Ordering {
        match (self.is_neg(), o.is_neg()) {
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            (false, false) => cmp_mag(&self.mag, &o.mag),
            (true, true) => cmp_mag(&o.mag, &self.mag),
        }
    }
    fn add_big(&self, o: &Big) -> Big {
        if self.neg == o.neg {
            Big { neg: self.neg, mag: add_mag(&self.mag, &o.mag) }
        } else {
            match cmp_mag(&self.mag, &o.mag) {
                Ordering::Equal => Big::zero(),
                Ordering::Greater => Big { neg: self.neg, mag: sub_mag(&self.mag, &o.mag) },
                Ordering::Less => Big { neg: o.neg, mag: sub_mag(&o.mag, &self.mag) },
            }
        }
    }
    fn sub_big(&self, o: &Big) -> Big {
        self.add_big(&o.negated())
    }
    fn mul_big(&self, o: &Big) -> Big {
        let m = mul_mag(&self.mag, &o.mag);
        if m.is_empty() {
            Big::zero()
        } else {
            Big { neg: self.neg != o.neg, mag: m }
        }
    }
    fn mul_u64(&self, m: u64) -> Big {
        let p = mul_mag_small(&self.mag, m);
        if p.is_empty() {
            Big::zero()
        } else {
            Big { neg: self.neg, mag: p }
        }
    }
    fn div_rem_trunc(&self, o: &Big) -> (Big, Big) {
        assert!(!o.is_zero());
        let (qm, rm) = div_rem_mag(&self.mag, &o.mag);
        let qneg = self.neg != o.neg;
        let rneg = self.neg;
        let q = if qm.is_empty() { Big::zero() } else { Big { neg: qneg, mag: qm } };
        let r = if rm.is_empty() { Big::zero() } else { Big { neg: rneg, mag: rm } };
        (q, r)
    }
    fn div_exact_mag(&self, o: &Big) -> Big {
        let (q, r) = self.div_rem_trunc(o);
        assert!(r.is_zero(), "non-exact integer division");
        q
    }
    #[allow(dead_code)]
    fn div_small_exact(&self, d: u64) -> Big {
        let dd = Big::from_u64(d);
        self.div_exact_mag(&dd)
    }
    fn pow_u64(base: u64, mut exp: usize) -> Big {
        let mut b = Big::from_u64(base);
        let mut r = Big::one();
        while exp > 0 {
            if exp & 1 == 1 {
                r = r.mul_big(&b);
            }
            exp >>= 1;
            if exp > 0 {
                b = b.mul_big(&b);
            }
        }
        r
    }
    fn to_dec_string(&self) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut s = String::new();
        if self.neg {
            s.push('-');
        }
        let n = self.mag.len();
        s.push_str(&self.mag[n - 1].to_string());
        for i in (0..n - 1).rev() {
            s.push_str(&format!("{:09}", self.mag[i]));
        }
        s
    }
}

fn isqrt_big(n: &Big) -> Big {
    assert!(!n.is_neg());
    if n.is_zero() {
        return Big::zero();
    }
    let k = (n.mag.len() + 1) / 2 + 1;
    let mut xmag = vec![0u32; k];
    xmag[k - 1] = 1; // BASE^(k-1) is an upper bound on sqrt(n)
    let mut x = Big { neg: false, mag: xmag };
    loop {
        let (q, _) = n.div_rem_trunc(&x);
        let s = x.add_big(&q);
        let (y, _) = s.div_rem_trunc(&Big::from_u64(2));
        if y.cmp_big(&x) != Ordering::Less {
            break;
        }
        x = y;
    }
    // adjust to exact floor
    loop {
        let sq = x.mul_big(&x);
        if sq.cmp_big(n) == Ordering::Greater {
            x = x.sub_big(&Big::one());
        } else {
            break;
        }
    }
    loop {
        let xp = x.add_big(&Big::one());
        let sq = xp.mul_big(&xp);
        if sq.cmp_big(n) != Ordering::Greater {
            x = xp;
        } else {
            break;
        }
    }
    x
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Rat {
    n: Big,
    d: Big, // positive, reduced
}

impl Rat {
    fn zero() -> Rat {
        Rat { n: Big::zero(), d: Big::one() }
    }
    fn one() -> Rat {
        Rat { n: Big::one(), d: Big::one() }
    }
    fn from_i64(x: i64) -> Rat {
        Rat { n: Big::from_i64(x), d: Big::one() }
    }
    fn from_big(x: Big) -> Rat {
        Rat { n: x, d: Big::one() }
    }
    fn new(mut n: Big, mut d: Big) -> Rat {
        assert!(!d.is_zero(), "rational denominator zero");
        if d.is_neg() {
            d = d.negated();
            n = n.negated();
        }
        if n.is_zero() {
            return Rat::zero();
        }
        let g = gcd_mag(&n.mag, &d.mag);
        if !g.is_empty() && !(g.len() == 1 && g[0] == 1) {
            let gb = Big { neg: false, mag: g };
            n = n.div_exact_mag(&gb);
            d = d.div_exact_mag(&gb);
        }
        Rat { n, d }
    }
    fn is_zero(&self) -> bool {
        self.n.is_zero()
    }
    fn is_neg(&self) -> bool {
        self.n.is_neg()
    }
    fn abs(&self) -> Rat {
        Rat { n: self.n.abs(), d: self.d.clone() }
    }
    fn add(&self, o: &Rat) -> Rat {
        Rat::new(self.n.mul_big(&o.d).add_big(&o.n.mul_big(&self.d)), self.d.mul_big(&o.d))
    }
    fn sub(&self, o: &Rat) -> Rat {
        Rat::new(self.n.mul_big(&o.d).sub_big(&o.n.mul_big(&self.d)), self.d.mul_big(&o.d))
    }
    fn mul(&self, o: &Rat) -> Rat {
        Rat::new(self.n.mul_big(&o.n), self.d.mul_big(&o.d))
    }
    fn div(&self, o: &Rat) -> Rat {
        assert!(!o.is_zero(), "rational division by zero");
        Rat::new(self.n.mul_big(&o.d), self.d.mul_big(&o.n))
    }
    fn cmp_rat(&self, o: &Rat) -> Ordering {
        let a = self.n.mul_big(&o.d);
        let b = o.n.mul_big(&self.d);
        a.cmp_big(&b)
    }
    fn pow(&self, e: usize) -> Rat {
        let mut r = Rat::one();
        for _ in 0..e {
            r = r.mul(self);
        }
        r
    }
}

fn parse_rat(s: &str) -> Result<Rat, String> {
    let t = s.trim();
    if t.is_empty() {
        return Err("empty decimal".to_string());
    }
    let (neg, rest) = if let Some(r) = t.strip_prefix('-') {
        (true, r)
    } else if let Some(r) = t.strip_prefix('+') {
        (false, r)
    } else {
        (false, t)
    };
    let (mant, exp_part) = match rest.find(['e', 'E']) {
        Some(p) => (&rest[..p], Some(&rest[p + 1..])),
        None => (rest, None),
    };
    let exp: i64 = match exp_part {
        Some(e) => e.parse::<i64>().map_err(|_| format!("bad exponent in {s}"))?,
        None => 0,
    };
    let mut digits = String::new();
    let mut frac_digits: i64 = 0;
    let mut seen_dot = false;
    for ch in mant.chars() {
        if ch == '.' {
            if seen_dot {
                return Err(format!("two decimal points in {s}"));
            }
            seen_dot = true;
        } else if ch.is_ascii_digit() {
            digits.push(ch);
            if seen_dot {
                frac_digits += 1;
            }
        } else {
            return Err(format!("bad character in {s}"));
        }
    }
    if digits.is_empty() {
        return Err(format!("no digits in {s}"));
    }
    let mut num = Big::zero();
    for ch in digits.chars() {
        let digit = ch as u32 - '0' as u32;
        num = num.mul_u64(10).add_big(&Big::from_u64(digit as u64));
    }
    if neg {
        num = num.negated();
    }
    let scale = exp - frac_digits;
    if scale >= 0 {
        Ok(Rat::new(num.mul_big(&Big::pow_u64(10, scale as usize)), Big::one()))
    } else {
        Ok(Rat::new(num, Big::pow_u64(10, (-scale) as usize)))
    }
}

fn sqrt_rat_interval(x: &Rat, bits: usize) -> Result<(Rat, Rat), String> {
    if x.is_neg() || x.is_zero() {
        return Err("sqrt of non-positive rational".to_string());
    }
    // Scale by 2^bits and enclose sqrt(x) by [floor(sqrt(floor(x*S^2)))/S, (floor+1)/S]
    let s = Big::pow_u64(2, bits);
    let s2 = Big::pow_u64(2, 2 * bits);
    let scaled_num = x.n.mul_big(&s2);
    let (nf, rem) = scaled_num.div_rem_trunc(&x.d);
    let root = isqrt_big(&nf);
    let lo = Rat::new(root.clone(), s.clone());
    // Check exact square x*S^2 == root^2
    let lhs = x.n.mul_big(&s2);
    let rhs = root.mul_big(&root).mul_big(&x.d);
    if lhs.cmp_big(&rhs) == Ordering::Equal {
        return Ok((lo.clone(), lo));
    }
    let hi = Rat::new(root.add_big(&Big::one()), s);
    let _ = rem;
    Ok((lo, hi))
}

fn div_floor_signed(n: &Big, d: &Big) -> Big {
    assert!(!d.is_zero());
    let (q, r) = n.div_rem_trunc(d);
    let neg_d = d.is_neg();
    let r_neg = r.is_neg();
    let r_zero = r.is_zero();
    let q_neg = q.is_neg();
    // truncation remainder has sign of n; floor adjustment when signs differ between n and d
    if !r_zero && (r_neg != neg_d) {
        let _ = q_neg;
        return q.sub_big(&Big::one());
    }
    q
}

fn div_ceil_signed(n: &Big, d: &Big) -> Big {
    assert!(!d.is_zero());
    let (q, r) = n.div_rem_trunc(d);
    let neg_d = d.is_neg();
    let r_neg = r.is_neg();
    if !r.is_zero() && (r_neg == neg_d) {
        return q.add_big(&Big::one());
    }
    q
}

fn fixed_decimal(r: &Rat, digits: usize, upward: bool) -> String {
    let scale = Big::pow_u64(10, digits);
    let n = r.n.mul_big(&scale);
    let q = if upward {
        div_ceil_signed(&n, &r.d)
    } else {
        div_floor_signed(&n, &r.d)
    };
    let neg = q.is_neg();
    let abs = q.abs();
    let (whole, frac) = abs.div_rem_trunc(&scale);
    let mut frac_str = frac.to_dec_string();
    if frac_str == "0" {
        frac_str = String::new();
    }
    while frac_str.len() < digits {
        frac_str.insert(0, '0');
    }
    let mut out = String::new();
    if neg {
        out.push('-');
    }
    out.push_str(&whole.to_dec_string());
    if digits > 0 {
        out.push('.');
        if frac_str.len() > digits {
            frac_str.truncate(digits);
        }
        out.push_str(&frac_str);
    }
    out
}

#[derive(Clone, Debug)]
struct FeBounds {
    pc_lo: Rat,
    pc_hi: Rat,
    width_ppm: Rat,
    h_sup: Rat,
    #[allow(dead_code)]
    terms: usize,
}

fn solve_fe(
    mx: &Rat,
    my: &Rat,
    cxx: &Rat,
    cyy: &Rat,
    cxy: &Rat,
    hbr: &Rat,
    terms: usize,
) -> Result<FeBounds, String> {
    if hbr.cmp_rat(&Rat::zero()) != Ordering::Greater {
        return Err("hbr must be positive".to_string());
    }
    let det = cxx.mul(cyy).sub(&cxy.mul(cxy));
    if det.cmp_rat(&Rat::zero()) != Ordering::Greater {
        return Err("covariance determinant is not positive".to_string());
    }
    let k00 = cyy.div(&det);
    let k11 = cxx.div(&det);
    let k01 = Rat::zero().sub(&cxy).div(&det);

    // h(x,y) = q(x,y)/2 = h20*x^2 + h11*x*y + h02*y^2 + h10*x + h01*y + h00
    let two = Rat::from_i64(2);
    let h20 = k00.div(&two);
    let h11 = k01.clone();
    let h02 = k11.div(&two);
    let h10 = Rat::zero().sub(&k00.mul(mx).add(&k01.mul(my)));
    let h01 = Rat::zero().sub(&k01.mul(mx).add(&k11.mul(my)));
    let h00 = k00
        .mul(mx)
        .mul(mx)
        .add(&k01.mul(mx).mul(my).mul(&two))
        .add(&k11.mul(my).mul(my))
        .div(&two);

    let hcoeffs = [h20, h11, h02, h10, h01, h00];
    let monoms: [(usize, usize); 6] = [(2, 0), (1, 1), (0, 2), (1, 0), (0, 1), (0, 0)];
    let mut dcommon = Big::one();
    for h in &hcoeffs {
        let g = gcd_mag(&dcommon.mag, &h.d.mag);
        let gb = if g.is_empty() { Big::one() } else { Big { neg: false, mag: g } };
        let l = dcommon.mul_big(&h.d).div_exact_mag(&gb);
        dcommon = l;
    }
    let mut h_int: Vec<((usize, usize), Big)> = Vec::new();
    for (c, m) in hcoeffs.iter().zip(monoms.iter()) {
        let factor = dcommon.div_exact_mag(&c.d);
        let ci = c.n.mul_big(&factor);
        if !ci.is_zero() {
            h_int.push((*m, ci));
        }
    }
    // D^k powers
    let mut dpow = Vec::with_capacity(terms + 1);
    dpow.push(Big::one());
    for _ in 0..terms {
        let last = dpow.last().unwrap().clone();
        dpow.push(last.mul_big(&dcommon));
    }
    // Factorials and binomial table
    let maxf = 2 * terms + 2;
    let mut fact = Vec::with_capacity(maxf + 1);
    fact.push(Big::one());
    for i in 1..=maxf {
        let last = fact[i - 1].clone();
        fact.push(last.mul_u64(i as u64));
    }
    let mut binom: Vec<Vec<Big>> = Vec::with_capacity(terms + 1);
    for s in 0..=terms {
        let mut row = Vec::with_capacity(s + 1);
        for i in 0..=s {
            if i == 0 || i == s {
                row.push(Big::one());
            } else {
                let v = binom[s - 1][i - 1].add_big(&binom[s - 1][i]);
                row.push(v);
            }
        }
        binom.push(row);
    }
    // Moment denominators Den_s = 4^s * (s!)^2 * (s+1)
    let mut den_s = Vec::with_capacity(terms + 1);
    for s in 0..=terms {
        let f = &fact[s];
        let d = Big::pow_u64(2, 2 * s)
            .mul_big(&f.mul_big(f))
            .mul_u64((s + 1) as u64);
        den_s.push(d);
    }
    // R powers exact
    let mut rpow = Vec::with_capacity(2 * terms + 3);
    rpow.push(Rat::one());
    for _ in 0..(2 * terms + 2) {
        let last = rpow.last().unwrap().clone();
        rpow.push(last.mul(hbr));
    }
    // Polynomial powers H^k (integer coefficients)
    let mut poly: BTreeMap<(usize, usize), Big> = BTreeMap::new();
    poly.insert((0, 0), Big::one());
    let mut series = Rat::zero();
    for k in 0..=terms {
        // Accumulate exact integer moment sums per degree s
        let mut acc: Vec<Big> = vec![Big::zero(); k + 1];
        for ((a, b), coef) in &poly {
            if a % 2 == 0 && b % 2 == 0 {
                let i = a / 2;
                let j = b / 2;
                let s = i + j;
                if s <= k {
                    let f1 = fact[2 * i].clone();
                    let f2 = fact[2 * j].clone();
                    let c = binom[s][i].clone();
                    let moment_factor = f1.mul_big(&f2).mul_big(&c);
                    let term = coef.mul_big(&moment_factor);
                    acc[s] = acc[s].add_big(&term);
                }
            }
        }
        let mut sum_s = Rat::zero();
        for s in 0..=k {
            if acc[s].is_zero() {
                continue;
            }
            let rp = &rpow[2 * s + 2];
            let num = acc[s].mul_big(&rp.n);
            let den = rp.d.mul_big(&den_s[s]);
            sum_s = sum_s.add(&Rat::new(num, den));
        }
        // h^k integration carries 1/D^k and coefficient (-1)^k/k!
        let mut ik = sum_s.div(&Rat::from_big(dpow[k].clone()));
        ik = ik.div(&Rat::from_big(fact[k].clone()));
        if k % 2 == 1 {
            ik = Rat::zero().sub(&ik);
        }
        series = series.add(&ik);
        if k < terms {
            let mut next: BTreeMap<(usize, usize), Big> = BTreeMap::new();
            for ((a, b), coef) in &poly {
                for ((ha, hb), hc) in &h_int {
                    let key = (a + ha, b + hb);
                    let val = coef.mul_big(hc);
                    let entry = next.entry(key).or_insert_with(Big::zero);
                    *entry = entry.add_big(&val);
                }
            }
            poly = next;
        }
    }
    // Rigorous upper bound H >= max h over the disk. Evaluate the expanded
    // quadratic h polynomial with interval arithmetic over the enclosing box
    // [-R,R] x [-R,R], preserving the covariance cancellation that a shifted
    // triangle bound loses for large correlated misses.
    let r2 = hbr.mul(hbr);
    let mut h_lo = Rat::zero();
    let mut h_hi = Rat::zero();
    let add_interval_term = |c: &Rat, lo: &Rat, hi: &Rat, acc_lo: &mut Rat, acc_hi: &mut Rat| {
        if c.is_neg() {
            *acc_lo = acc_lo.add(&c.mul(hi));
            *acc_hi = acc_hi.add(&c.mul(lo));
        } else {
            *acc_lo = acc_lo.add(&c.mul(lo));
            *acc_hi = acc_hi.add(&c.mul(hi));
        }
    };
    let zero = Rat::zero();
    let neg_r2 = Rat::zero().sub(&r2);
    // x^2, y^2 in [0, R^2]; x*y in [-R^2, R^2]; x,y in [-R,R]
    add_interval_term(&hcoeffs[0], &zero, &r2, &mut h_lo, &mut h_hi);
    add_interval_term(&hcoeffs[1], &neg_r2, &r2, &mut h_lo, &mut h_hi);
    add_interval_term(&hcoeffs[2], &zero, &r2, &mut h_lo, &mut h_hi);
    let neg_r = Rat::zero().sub(hbr);
    add_interval_term(&hcoeffs[3], &neg_r, hbr, &mut h_lo, &mut h_hi);
    add_interval_term(&hcoeffs[4], &neg_r, hbr, &mut h_lo, &mut h_hi);
    let _ = h_lo;
    h_hi = h_hi.add(&hcoeffs[5]);
    let h_sup = h_hi;
    // sqrt(det) outward dyadic interval (192 fractional bits)
    let (sqrt_lo, sqrt_hi) = sqrt_rat_interval(&det, 192)?;
    // Series / (2*sqrt(det)) interval
    let denom_lo = sqrt_lo.mul(&two);
    let denom_hi = sqrt_hi.mul(&two);
    let series_lo;
    let series_hi;
    if series.is_neg() {
        series_lo = series.div(&denom_lo);
        series_hi = series.div(&denom_hi);
    } else {
        series_lo = series.div(&denom_hi);
        series_hi = series.div(&denom_lo);
    }
    // Taylor remainder bound R_K <= H^(K+1)/(K+1)!.
    let rem_series = if h_sup.is_zero() {
        Rat::zero()
    } else {
        h_sup.pow(terms + 1).div(&Rat::from_big(fact[terms + 1].clone()))
    };
    // Pc remainder <= R^2 * rem_series / (2*sqrt(det)); use sqrt_lo for upper.
    let rem_bound = hbr.mul(hbr).mul(&rem_series).div(&denom_lo);
    let pc_lo = series_lo.sub(&rem_bound);
    let pc_hi = series_hi.add(&rem_bound);
    let width_ppm = pc_hi.sub(&pc_lo).mul(&Rat::from_i64(1_000_000));
    Ok(FeBounds { pc_lo, pc_hi, width_ppm, h_sup, terms })
}

fn ppm_lo(b: &FeBounds) -> Rat {
    b.pc_lo.mul(&Rat::from_i64(1_000_000))
}
fn ppm_hi(b: &FeBounds) -> Rat {
    b.pc_hi.mul(&Rat::from_i64(1_000_000))
}

fn contains_rat(lo: &Rat, hi: &Rat, v: &Rat) -> bool {
    lo.cmp_rat(v) != Ordering::Greater && hi.cmp_rat(v) != Ordering::Less
}

fn main() {
    let two_terms = 18usize;
    // Case A: dimensionless synthetic B-plane encounter from orbit-rev.
    let mx = parse_rat("8").unwrap();
    let my = parse_rat("-12").unwrap();
    let cxx = parse_rat("200").unwrap();
    let cyy = parse_rat("128").unwrap();
    let cxy = parse_rat("-24").unwrap();
    let hbr = parse_rat("4").unwrap();
    let syn = solve_fe(&mx, &my, &cxx, &cyy, &cxy, &hbr, two_terms).expect("synthetic case failed");
    let syn_ref = parse_rat("26241.2818662106").unwrap();
    let syn_contains = contains_rat(&ppm_lo(&syn), &ppm_hi(&syn), &syn_ref);

    // Cross-order reference enclosure: K=22 independently recomputed.
    let syn_ref22 = solve_fe(&mx, &my, &cxx, &cyy, &cxy, &hbr, 22).expect("reference order failed");
    let order_overlap = ppm_lo(&syn).cmp_rat(&ppm_hi(&syn_ref22)) != Ordering::Greater
        && ppm_lo(&syn_ref22).cmp_rat(&ppm_hi(&syn)) != Ordering::Greater;

    // Case B: NASA Appendix N / CARA ICON CDM RTN encounter-plane projection
    // (public NASA CARA ICON worked example; RTN relative state and summed
    // RTN covariance projected perpendicular to relative velocity).
    let nmx = parse_rat("-1938.2127857272444").unwrap();
    let nmy = parse_rat("57.29750180475336").unwrap();
    let ncxx = parse_rat("2004397.931078692").unwrap();
    let ncyy = parse_rat("1705.1573550089574").unwrap();
    let ncxy = parse_rat("-54756.65000589259").unwrap();
    let nhbr = parse_rat("4.5").unwrap();
    let nasa = solve_fe(&nmx, &nmy, &ncxx, &ncyy, &ncxy, &nhbr, two_terms).expect("NASA case failed");
    let nasa_ref = parse_rat("183.0875336236782").unwrap();
    let nasa_contains = contains_rat(&ppm_lo(&nasa), &ppm_hi(&nasa), &nasa_ref);

    // Scale-invariance check (NASA-physical-ish kilometre scaling of synthetic):
    let scale = parse_rat("1000").unwrap();
    let s_mx = mx.mul(&scale);
    let s_my = my.mul(&scale);
    let s2 = scale.mul(&scale);
    let s_cxx = cxx.mul(&s2);
    let s_cyy = cyy.mul(&s2);
    let s_cxy = cxy.mul(&s2);
    let s_hbr = hbr.mul(&scale);
    let scaled = solve_fe(&s_mx, &s_my, &s_cxx, &s_cyy, &s_cxy, &s_hbr, two_terms).expect("scaled case failed");
    let scaled_ppm_lo = ppm_lo(&scaled);
    let scaled_ppm_hi = ppm_hi(&scaled);
    // Scale invariance is checked to well below one ppm (dyadic sqrt rounding
    // can differ in the last sealed bits between equivalent scales).
    let scale_overlap = scaled_ppm_lo.cmp_rat(&ppm_hi(&syn)) != Ordering::Greater
        && ppm_lo(&syn).cmp_rat(&scaled_ppm_hi) != Ordering::Greater;
    let scale_delta_lo = scaled_ppm_lo.sub(&ppm_lo(&syn)).abs();
    let scale_delta_hi = scaled_ppm_hi.sub(&ppm_hi(&syn)).abs();
    let tiny = Rat::new(Big::one(), Big::pow_u64(10, 3)); // 1e-3 ppm tolerance
    let scaled_exact_equal = scale_overlap
        && scale_delta_lo.cmp_rat(&tiny) != Ordering::Greater
        && scale_delta_hi.cmp_rat(&tiny) != Ordering::Greater;

    // HBR perturbation monotonicity: enlarging the disk can only increase Pc.
    let hbr2 = parse_rat("4.5").unwrap();
    let pert = solve_fe(&mx, &my, &cxx, &cyy, &cxy, &hbr2, two_terms).expect("hbr perturbation failed");
    let hbr_monotonic = ppm_lo(&pert).cmp_rat(&ppm_hi(&syn)) != Ordering::Less;

    // Fail-closed invalid covariance determinant (det = 1*1 - 2*2 < 0).
    let bad_cxx = parse_rat("1").unwrap();
    let bad_cyy = parse_rat("1").unwrap();
    let bad_cxy = parse_rat("2").unwrap();
    let invalid_rejected = solve_fe(&mx, &my, &bad_cxx, &bad_cyy, &bad_cxy, &hbr, two_terms).is_err();

    // Fail-closed inconsistent perturbation: negative radius / degenerate hbr.
    let bad_hbr = parse_rat("-4").unwrap();
    let tamper_rejected = solve_fe(&mx, &my, &cxx, &cyy, &cxy, &bad_hbr, two_terms).is_err();

    let width = {
        let ws = syn.width_ppm.clone();
        let wn = nasa.width_ppm.clone();
        if ws.cmp_rat(&wn) == Ordering::Greater { ws } else { wn }
    };

    println!("certified_fe_model dyadic_interval_zero_float");
    println!("certified_fe_terms {}", two_terms);
    println!("certified_fe_reference_order_terms 22");
    println!("certified_fe_reference_order_overlap {}", if order_overlap { 1 } else { 0 });
    println!("certified_fe_synthetic_miss 8 -12");
    println!("certified_fe_synthetic_cov 200 128 -24");
    println!("certified_fe_synthetic_hbr 4");
    println!("certified_fe_synthetic_ppm_lo {}", fixed_decimal(&ppm_lo(&syn), 9, false));
    println!("certified_fe_synthetic_ppm_hi {}", fixed_decimal(&ppm_hi(&syn), 9, true));
    println!("certified_fe_synthetic_width_ppm {}", fixed_decimal(&syn.width_ppm, 12, true));
    println!("certified_fe_synthetic_h_sup {}", fixed_decimal(&syn.h_sup, 9, true));
    println!("certified_fe_nasa_ppm_lo {}", fixed_decimal(&ppm_lo(&nasa), 12, false));
    println!("certified_fe_nasa_ppm_hi {}", fixed_decimal(&ppm_hi(&nasa), 12, true));
    println!("certified_fe_nasa_width_ppm {}", fixed_decimal(&nasa.width_ppm, 12, true));
    println!("certified_fe_nasa_contains_reference {}", if nasa_contains { 1 } else { 0 });
    println!("certified_fe_scale_invariance {}", if scaled_exact_equal { 1 } else { 0 });
    println!("certified_fe_scaled_ppm_lo {}", fixed_decimal(&scaled_ppm_lo, 9, false));
    println!("certified_fe_scaled_ppm_hi {}", fixed_decimal(&scaled_ppm_hi, 9, true));
    println!("certified_fe_hbr_monotonic {}", if hbr_monotonic { 1 } else { 0 });
    println!("certified_fe_hbr2_ppm_lo {}", fixed_decimal(&ppm_lo(&pert), 9, false));
    println!("certified_fe_hbr2_ppm_hi {}", fixed_decimal(&ppm_hi(&pert), 9, true));
    println!("certified_fe_invalid_cov_rejected {}", if invalid_rejected { 1 } else { 0 });
    println!("certified_fe_tamper_rejected {}", if tamper_rejected { 1 } else { 0 });
    println!("certified_fe_contains_reference {}", if syn_contains { 1 } else { 0 });
    println!("certified_fe_width_ppm {}", fixed_decimal(&width, 12, true));

    let ok = order_overlap
        && syn_contains
        && nasa_contains
        && scaled_exact_equal
        && hbr_monotonic
        && invalid_rejected
        && tamper_rejected
        && width.cmp_rat(&Rat::from_i64(1)) == Ordering::Less
        && syn.width_ppm.cmp_rat(&Rat::from_i64(1)) == Ordering::Less
        && nasa.width_ppm.cmp_rat(&Rat::from_i64(1)) == Ordering::Less;
    if ok {
        println!("certified_fe_result ok");
    } else {
        println!("certified_fe_result fail");
        std::process::exit(1);
    }
}
