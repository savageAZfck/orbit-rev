// dyadic.rs - exact signed dyadic interval arithmetic for the Fisher experiment.
//
// Pure Rust, no external crates.  Values are arbitrary-precision integers
// with an explicit power-of-two exponent.  Every interval operation rounds
// outward to a 120-bit significand, so no bottom-tier Tier 3 entry can
// collapse to a floating-point zero regardless of depth.

#![allow(dead_code)]

use std::cmp::Ordering;

pub const PREC: u32 = 120;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Round {
    Down, // toward -infinity
    Up,   // toward +infinity
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Big {
    neg: bool,
    limbs: Vec<u32>, // little-endian, no trailing zero limbs
}

impl Big {
    pub fn zero() -> Big {
        Big { neg: false, limbs: Vec::new() }
    }
    pub fn one() -> Big {
        Big { neg: false, limbs: vec![1] }
    }
    fn from_u64(v: u64) -> Big {
        if v == 0 {
            return Big::zero();
        }
        let mut limbs = vec![v as u32];
        if (v >> 32) != 0 {
            limbs.push((v >> 32) as u32);
        }
        Big { neg: false, limbs }
    }
    pub fn from_i128(v: i128) -> Big {
        if v == 0 {
            return Big::zero();
        }
        let neg = v < 0;
        let mag: u128 = if neg { (-(v + 1)) as u128 + 1 } else { v as u128 };
        let lo = mag as u64;
        let hi = (mag >> 64) as u64;
        let mut limbs = Vec::new();
        limbs.push(lo as u32);
        limbs.push((lo >> 32) as u32);
        if hi != 0 {
            limbs.push(hi as u32);
            limbs.push((hi >> 32) as u32);
        }
        let mut b = Big { neg, limbs };
        b.norm();
        b
    }
    fn norm(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.neg = false;
        }
    }
    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }
    pub fn is_neg(&self) -> bool {
        self.neg && !self.is_zero()
    }
    pub fn signum(&self) -> i32 {
        if self.is_zero() { 0 } else if self.neg { -1 } else { 1 }
    }
    pub fn bit_len(&self) -> u32 {
        match self.limbs.last() {
            None => 0,
            Some(&top) => (self.limbs.len() as u32 - 1) * 32 + (32 - top.leading_zeros()),
        }
    }
    pub fn get_bit(&self, i: u32) -> bool {
        let limb = (i / 32) as usize;
        if limb >= self.limbs.len() {
            false
        } else {
            ((self.limbs[limb] >> (i % 32)) & 1) != 0
        }
    }
    fn set_bit(&mut self, i: u32) {
        let limb = (i / 32) as usize;
        if limb >= self.limbs.len() {
            self.limbs.resize(limb + 1, 0);
        }
        self.limbs[limb] |= 1u32 << (i % 32);
    }
    fn cmp_abs(&self, other: &Big) -> Ordering {
        if self.limbs.len() != other.limbs.len() {
            return self.limbs.len().cmp(&other.limbs.len());
        }
        for i in (0..self.limbs.len()).rev() {
            let o = self.limbs[i].cmp(&other.limbs[i]);
            if o != Ordering::Equal {
                return o;
            }
        }
        Ordering::Equal
    }
    pub fn cmp_signed(&self, other: &Big) -> Ordering {
        if self.neg != other.neg {
            if self.is_zero() && other.is_zero() {
                return Ordering::Equal;
            }
            return if self.neg { Ordering::Less } else { Ordering::Greater };
        }
        let a = self.cmp_abs(other);
        if self.neg { a.reverse() } else { a }
    }
    fn add_abs(a: &Big, b: &Big) -> Big {
        let n = a.limbs.len().max(b.limbs.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u64;
        for i in 0..n {
            let av = *a.limbs.get(i).unwrap_or(&0) as u64;
            let bv = *b.limbs.get(i).unwrap_or(&0) as u64;
            let s = av + bv + carry;
            out.push((s & 0xffff_ffff) as u32);
            carry = s >> 32;
        }
        if carry != 0 {
            out.push(carry as u32);
        }
        let mut r = Big { neg: false, limbs: out };
        r.norm();
        r
    }
    // requires |a| >= |b|
    fn sub_abs(a: &Big, b: &Big) -> Big {
        let mut out = Vec::with_capacity(a.limbs.len());
        let mut borrow = 0i64;
        for i in 0..a.limbs.len() {
            let av = a.limbs[i] as i64;
            let bv = *b.limbs.get(i).unwrap_or(&0) as i64;
            let mut d = av - bv - borrow;
            if d < 0 {
                d += 1i64 << 32;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(d as u32);
        }
        let mut r = Big { neg: false, limbs: out };
        r.norm();
        r
    }
    pub fn add(&self, other: &Big) -> Big {
        if self.neg == other.neg {
            let mut r = Big::add_abs(self, other);
            r.neg = self.neg;
            r.norm();
            r
        } else {
            let c = self.cmp_abs(other);
            match c {
                Ordering::Equal => Big::zero(),
                Ordering::Greater => {
                    let mut r = Big::sub_abs(self, other);
                    r.neg = self.neg;
                    r.norm();
                    r
                }
                Ordering::Less => {
                    let mut r = Big::sub_abs(other, self);
                    r.neg = other.neg;
                    r.norm();
                    r
                }
            }
        }
    }
    pub fn sub(&self, other: &Big) -> Big {
        let mut n = other.clone();
        if !n.is_zero() {
            n.neg = !n.neg;
        }
        self.add(&n)
    }
    pub fn neg(&self) -> Big {
        let mut r = self.clone();
        if !r.is_zero() {
            r.neg = !r.neg;
        }
        r
    }
    pub fn mul(&self, other: &Big) -> Big {
        if self.is_zero() || other.is_zero() {
            return Big::zero();
        }
        let mut out = vec![0u32; self.limbs.len() + other.limbs.len()];
        for i in 0..self.limbs.len() {
            let mut carry = 0u64;
            for j in 0..other.limbs.len() {
                let idx = i + j;
                let cur = out[idx] as u64
                    + (self.limbs[i] as u64) * (other.limbs[j] as u64)
                    + carry;
                out[idx] = (cur & 0xffff_ffff) as u32;
                carry = cur >> 32;
            }
            let mut k = i + other.limbs.len();
            while carry != 0 {
                if k >= out.len() {
                    out.push(0);
                }
                let cur = out[k] as u64 + carry;
                out[k] = (cur & 0xffff_ffff) as u32;
                carry = cur >> 32;
                k += 1;
            }
        }
        let mut r = Big { neg: self.neg ^ other.neg, limbs: out };
        r.norm();
        r
    }
    pub fn mul_u32(&self, m: u32) -> Big {
        if m == 0 || self.is_zero() {
            return Big::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u64;
        for &limb in &self.limbs {
            let cur = (limb as u64) * (m as u64) + carry;
            out.push((cur & 0xffff_ffff) as u32);
            carry = cur >> 32;
        }
        if carry != 0 {
            out.push(carry as u32);
        }
        let mut r = Big { neg: self.neg, limbs: out };
        r.norm();
        r
    }
    pub fn shl(&self, bits: u32) -> Big {
        if self.is_zero() || bits == 0 {
            return self.clone();
        }
        let limb_shift = (bits / 32) as usize;
        let bit_shift = bits % 32;
        let mut out = vec![0u32; limb_shift + self.limbs.len() + 1];
        if bit_shift == 0 {
            for (i, &v) in self.limbs.iter().enumerate() {
                out[i + limb_shift] = v;
            }
        } else {
            let mut carry = 0u32;
            for (i, &v) in self.limbs.iter().enumerate() {
                out[i + limb_shift] = (v << bit_shift) | carry;
                carry = v >> (32 - bit_shift);
            }
            if carry != 0 {
                out[limb_shift + self.limbs.len()] = carry;
            }
        }
        let mut r = Big { neg: self.neg, limbs: out };
        r.norm();
        r
    }
    // absolute value shifted right by bits, plus remainder flag (any low bit set)
    fn shr_abs_with_rem(&self, bits: u32) -> (Big, bool) {
        if bits == 0 {
            return (Big { neg: false, limbs: self.limbs.clone() }, false);
        }
        let limb_shift = (bits / 32) as usize;
        let bit_shift = bits % 32;
        if limb_shift >= self.limbs.len() {
            let rem = !self.is_zero();
            return (Big::zero(), rem);
        }
        let mut rem = false;
        if bit_shift == 0 {
            for i in 0..limb_shift {
                if self.limbs[i] != 0 {
                    rem = true;
                    break;
                }
            }
            let mut out = self.limbs[limb_shift..].to_vec();
            let mut r = Big { neg: false, limbs: out.split_off(0) };
            r.norm();
            return (r, rem);
        }
        for i in 0..limb_shift {
            if self.limbs[i] != 0 {
                rem = true;
            }
        }
        if (self.limbs[limb_shift] & ((1u32 << bit_shift) - 1)) != 0 {
            rem = true;
        }
        let mut out = Vec::with_capacity(self.limbs.len() - limb_shift);
        for i in limb_shift..self.limbs.len() {
            let lo = self.limbs[i] >> bit_shift;
            let hi = if i + 1 < self.limbs.len() {
                self.limbs[i + 1] << (32 - bit_shift)
            } else {
                0
            };
            out.push(lo | hi);
        }
        let mut r = Big { neg: false, limbs: out };
        r.norm();
        (r, rem)
    }
    pub fn shr(&self, bits: u32) -> Big {
        let (m, _) = self.shr_abs_with_rem(bits);
        let mut r = m;
        r.neg = self.neg;
        r.norm();
        r
    }
    // unsigned divmod for absolute values
    pub fn divmod_abs(a: &Big, b: &Big) -> (Big, Big) {
        assert!(!b.is_zero(), "Big division by zero");
        let a = Big { neg: false, limbs: a.limbs.clone() };
        let b = Big { neg: false, limbs: b.limbs.clone() };
        if a.cmp_abs(&b) == Ordering::Less {
            return (Big::zero(), a);
        }
        let n = a.bit_len();
        let mut q = Big::zero();
        let mut r = Big::zero();
        for i in (0..n).rev() {
            r = r.shl(1);
            if a.get_bit(i) {
                if r.limbs.is_empty() {
                    r.limbs.push(1);
                } else {
                    r.limbs[0] |= 1;
                }
            }
            if r.cmp_abs(&b) != Ordering::Less {
                r = Big::sub_abs(&r, &b);
                q.set_bit(i);
            }
        }
        q.norm();
        r.norm();
        (q, r)
    }
    pub fn divmod_u32_abs(&self, d: u32) -> (Big, u32) {
        assert!(d != 0);
        let mut q = vec![0u32; self.limbs.len()];
        let mut rem = 0u64;
        for i in (0..self.limbs.len()).rev() {
            let cur = (rem << 32) | self.limbs[i] as u64;
            q[i] = (cur / d as u64) as u32;
            rem = cur % d as u64;
        }
        let mut r = Big { neg: false, limbs: q };
        r.norm();
        (r, rem as u32)
    }
    pub fn to_f64(&self) -> f64 {
        let mut x = 0.0f64;
        for &limb in self.limbs.iter().rev() {
            x = x * 4294967296.0 + limb as f64;
        }
        if self.neg { -x } else { x }
    }
}

#[derive(Clone, Debug)]
pub struct Dyadic {
    pub m: Big,
    pub exp: i32,
}

impl Dyadic {
    pub fn zero() -> Dyadic {
        Dyadic { m: Big::zero(), exp: 0 }
    }
    pub fn one() -> Dyadic {
        Dyadic { m: Big::one(), exp: 0 }
    }
    pub fn from_i128(v: i128) -> Dyadic {
        Dyadic { m: Big::from_i128(v), exp: 0 }
    }
    pub fn from_big(m: Big, exp: i32) -> Dyadic {
        if m.is_zero() {
            Dyadic::zero()
        } else {
            Dyadic { m, exp }
        }
    }
    pub fn is_zero(&self) -> bool {
        self.m.is_zero()
    }
    pub fn is_neg(&self) -> bool {
        self.m.is_neg()
    }
    pub fn signum(&self) -> i32 {
        self.m.signum()
    }
    fn align(&self, other: &Dyadic) -> (Big, Big, i32) {
        if self.m.is_zero() && other.m.is_zero() {
            return (Big::zero(), Big::zero(), 0);
        }
        let e = self.exp.min(other.exp);
        let a = self.m.shl((self.exp - e) as u32);
        let b = other.m.shl((other.exp - e) as u32);
        (a, b, e)
    }
    pub fn cmp_val(&self, other: &Dyadic) -> Ordering {
        let (a, b, _) = self.align(other);
        a.cmp_signed(&b)
    }
    pub fn add_exact(&self, other: &Dyadic) -> Dyadic {
        let (a, b, e) = self.align(other);
        let m = a.add(&b);
        if m.is_zero() { Dyadic::zero() } else { Dyadic { m, exp: e } }
    }
    pub fn sub_exact(&self, other: &Dyadic) -> Dyadic {
        let (a, b, e) = self.align(other);
        let m = a.sub(&b);
        if m.is_zero() { Dyadic::zero() } else { Dyadic { m, exp: e } }
    }
    pub fn mul_exact(&self, other: &Dyadic) -> Dyadic {
        if self.is_zero() || other.is_zero() {
            return Dyadic::zero();
        }
        Dyadic { m: self.m.mul(&other.m), exp: self.exp + other.exp }
    }
    pub fn round(&self, r: Round) -> Dyadic {
        let bits = self.m.bit_len();
        if bits <= PREC {
            return self.clone();
        }
        let shift = bits - PREC;
        let (q, rem) = self.m.shr_abs_with_rem(shift);
        let q_plus = if rem { q.add(&Big::one()) } else { q.clone() };
        let new_exp = self.exp + shift as i32;
        let out_m = match (self.m.is_neg(), r) {
            (false, Round::Down) => q,
            (false, Round::Up) => q_plus,
            (true, Round::Down) => q_plus.neg(),
            (true, Round::Up) => q.neg(),
        };
        if out_m.is_zero() {
            Dyadic::zero()
        } else {
            Dyadic { m: out_m, exp: new_exp }
        }
    }
    // exact quotient rounded to PREC significant bits in direction r
    pub fn div_by(&self, other: &Dyadic, r: Round) -> Dyadic {
        assert!(!other.is_zero(), "Dyadic division by zero");
        if self.is_zero() {
            return Dyadic::zero();
        }
        let a_neg = self.m.is_neg();
        let b_neg = other.m.is_neg();
        let neg = a_neg ^ b_neg;
        let a = Big { neg: false, limbs: self.m.limbs.clone() };
        let b = Big { neg: false, limbs: other.m.limbs.clone() };
        let alen = a.bit_len() as i32;
        let blen = b.bit_len() as i32;
        let need = PREC as i32 + 4 + (blen - alen).max(0);
        let k = need.max(0) as u32;
        let num = a.shl(k);
        let (q, rem) = Big::divmod_abs(&num, &b);
        let q_plus = if !rem.is_zero() { q.add(&Big::one()) } else { q.clone() };
        let out_abs = match (neg, r) {
            (false, Round::Down) => q,
            (false, Round::Up) => q_plus,
            (true, Round::Down) => q_plus,
            (true, Round::Up) => q,
        };
        let mut d = Dyadic {
            m: if neg { out_abs.neg() } else { out_abs },
            exp: self.exp - other.exp - k as i32,
        };
        if d.m.is_zero() {
            return Dyadic::zero();
        }
        d = d.round(r);
        d
    }
    pub fn div_by_u32(&self, c: u32, r: Round) -> Dyadic {
        assert!(c != 0);
        if self.is_zero() {
            return Dyadic::zero();
        }
        let neg = self.m.is_neg();
        let a = Big { neg: false, limbs: self.m.limbs.clone() };
        // Keep enough quotient bits before outward rounding.
        let k = PREC;
        let num = a.shl(k);
        let (q, rem) = num.divmod_u32_abs(c);
        let q_plus = if rem != 0 { q.add(&Big::one()) } else { q.clone() };
        let out_abs = match (neg, r) {
            (false, Round::Down) => q,
            (false, Round::Up) => q_plus,
            (true, Round::Down) => q_plus,
            (true, Round::Up) => q,
        };
        let mut d = Dyadic {
            m: if neg { out_abs.neg() } else { out_abs },
            exp: self.exp - k as i32,
        };
        if d.m.is_zero() {
            return Dyadic::zero();
        }
        d = d.round(r);
        d
    }
    pub fn to_f64(&self) -> f64 {
        let mut v = self.m.to_f64();
        if v == 0.0 {
            return 0.0;
        }
        v *= 2.0f64.powi(self.exp);
        v
    }
    // decimal scientific string with 17 significant digits, rounded toward -inf/+inf
    pub fn to_sci(&self, r: Round) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let neg = self.m.is_neg();
        let abs_m = Big { neg: false, limbs: self.m.limbs.clone() };
        let bl = abs_m.bit_len() as i32;
        // initial estimate of floor(log10(|value|))
        let mut e10 = (((bl as f64) + (self.exp as f64) - 1.0) * 0.3010299956639812).floor() as i32;
        let pow10 = |n: i32| -> Big {
            let mut p = Big::one();
            for _ in 0..n {
                p = p.mul_u32(10);
            }
            p
        };
        // compare |value| with 10^e10 exactly
        // robust adjustment using rational compare via scaling to common denominator
        let cmp_ge = |e: i32| -> bool {
            let p = pow10(e.abs());
            if e >= 0 {
                // abs_m * 2^exp >= 10^e
                if self.exp >= 0 {
                    abs_m.shl(self.exp as u32).cmp_signed(&p) != Ordering::Less
                } else {
                    abs_m.cmp_signed(&p.shl((-self.exp) as u32)) != Ordering::Less
                }
            } else {
                // abs_m * 2^exp >= 10^e = 1/10^|e|
                // multiply both sides by 10^|e| (and 2^-exp if negative handled by scaling)
                let lhs = abs_m.mul(&p);
                if self.exp >= 0 {
                    lhs.shl(self.exp as u32).cmp_signed(&Big::one()) != Ordering::Less
                } else {
                    lhs.cmp_signed(&Big::one().shl((-self.exp) as u32)) != Ordering::Less
                }
            }
        };
        while !cmp_ge(e10) {
            e10 -= 1;
        }
        while cmp_ge(e10 + 1) {
            e10 += 1;
        }
        let d: i32 = 17; // significant digits
        let p = d - 1 - e10; // scale by 10^p
        // scaled = |value| * 10^p = (abs_m * 2^exp * 10^p)
        let mut num = abs_m.clone();
        let mut den = Big::one();
        if self.exp >= 0 {
            num = num.shl(self.exp as u32);
        } else {
            den = den.shl((-self.exp) as u32);
        }
        if p >= 0 {
            num = num.mul(&pow10(p));
        } else {
            den = den.mul(&pow10(-p));
        }
        let (q, rem) = Big::divmod_abs(&num, &den);
        let ceil_abs = match (neg, r) {
            (false, Round::Up) => !rem.is_zero(),
            (true, Round::Down) => !rem.is_zero(),
            _ => false,
        };
        let mut digits: Vec<u32> = Vec::new();
        // ensure q has d digits
        let mut tmp = q.clone();
        if tmp.is_zero() {
            digits.push(0);
        } else {
            while !tmp.is_zero() {
                let (q2, r2) = tmp.divmod_u32_abs(10);
                digits.push(r2);
                tmp = q2;
            }
        }
        while digits.len() < d as usize {
            digits.push(0);
        }
        // least-significant first; increment if outward ceil
        if ceil_abs {
            let mut carry = 1u32;
            for x in digits.iter_mut() {
                let s = *x + carry;
                *x = s % 10;
                carry = s / 10;
                if carry == 0 {
                    break;
                }
            }
            if carry != 0 {
                digits.push(carry);
            }
        }
        // If rounding produced d+1 digits, adjust exponent and drop one
        if digits.len() > d as usize {
            e10 += 1;
            digits.truncate(d as usize);
        }
        while digits.len() < d as usize {
            digits.push(0);
        }
        let mut s = String::new();
        if neg && !(digits.iter().all(|&x| x == 0)) {
            s.push('-');
        }
        s.push(char::from_digit(digits[d as usize - 1], 10).unwrap());
        s.push('.');
        for i in (0..(d as usize - 1)).rev() {
            s.push(char::from_digit(digits[i], 10).unwrap());
        }
        s.push('e');
        s.push_str(&e10.to_string());
        s
    }
}

#[derive(Clone, Debug)]
pub struct Iv {
    pub lo: Dyadic,
    pub hi: Dyadic,
}

impl Iv {
    pub fn point(x: Dyadic) -> Iv {
        Iv { lo: x.clone(), hi: x }
    }
    pub fn from_i128(v: i128) -> Iv {
        Iv::point(Dyadic::from_i128(v))
    }
    pub fn new(lo: Dyadic, hi: Dyadic) -> Iv {
        assert!(lo.cmp_val(&hi) != Ordering::Greater, "invalid interval");
        Iv { lo, hi }
    }
    pub fn zero() -> Iv {
        Iv::from_i128(0)
    }
    pub fn one() -> Iv {
        Iv::from_i128(1)
    }
    pub fn is_nonnegative(&self) -> bool {
        self.lo.signum() >= 0
    }
    pub fn is_strictly_positive(&self) -> bool {
        self.lo.signum() > 0
    }
    pub fn add(&self, other: &Iv) -> Iv {
        let lo = self.lo.add_exact(&other.lo).round(Round::Down);
        let hi = self.hi.add_exact(&other.hi).round(Round::Up);
        Iv::new(lo, hi)
    }
    pub fn sub(&self, other: &Iv) -> Iv {
        let lo = self.lo.sub_exact(&other.hi).round(Round::Down);
        let hi = self.hi.sub_exact(&other.lo).round(Round::Up);
        Iv::new(lo, hi)
    }
    pub fn mul(&self, other: &Iv) -> Iv {
        let corners = [
            self.lo.mul_exact(&other.lo),
            self.lo.mul_exact(&other.hi),
            self.hi.mul_exact(&other.lo),
            self.hi.mul_exact(&other.hi),
        ];
        let mut minv = corners[0].clone();
        let mut maxv = corners[0].clone();
        for c in corners.iter().skip(1) {
            if c.cmp_val(&minv) == Ordering::Less {
                minv = c.clone();
            }
            if c.cmp_val(&maxv) == Ordering::Greater {
                maxv = c.clone();
            }
        }
        Iv::new(minv.round(Round::Down), maxv.round(Round::Up))
    }
    pub fn square(&self) -> Iv {
        if self.lo.signum() <= 0 && self.hi.signum() >= 0 {
            let a = self.lo.mul_exact(&self.lo);
            let b = self.hi.mul_exact(&self.hi);
            let mx = if a.cmp_val(&b) == Ordering::Greater { a } else { b };
            Iv::new(Dyadic::zero(), mx.round(Round::Up))
        } else {
            self.mul(self)
        }
    }
    pub fn div_pos(&self, other: &Iv) -> Iv {
        assert!(other.lo.signum() > 0, "interval division by non-positive denominator");
        // Evaluate all four endpoint quotients so a numerator interval that
        // straddles zero is enclosed correctly.
        let mut lo: Option<Dyadic> = None;
        let mut hi: Option<Dyadic> = None;
        for (num, den) in [
            (&self.lo, &other.lo),
            (&self.lo, &other.hi),
            (&self.hi, &other.lo),
            (&self.hi, &other.hi),
        ] {
            let qd = num.div_by(den, Round::Down);
            let qu = num.div_by(den, Round::Up);
            if lo.as_ref().map(|x| qd.cmp_val(x) == Ordering::Less).unwrap_or(true) {
                lo = Some(qd);
            }
            if hi.as_ref().map(|x| qu.cmp_val(x) == Ordering::Greater).unwrap_or(true) {
                hi = Some(qu);
            }
        }
        Iv::new(lo.unwrap(), hi.unwrap())
    }
    pub fn div_small(&self, c: u32) -> Iv {
        let lo = self.lo.div_by_u32(c, Round::Down);
        let hi = self.hi.div_by_u32(c, Round::Up);
        Iv::new(lo, hi)
    }
    pub fn mul_small(&self, c: u32) -> Iv {
        self.mul(&Iv::from_i128(c as i128))
    }
    pub fn cmp_const(&self, v: i128) -> Ordering {
        let c = Dyadic::from_i128(v);
        if self.hi.cmp_val(&c) == Ordering::Less {
            Ordering::Less
        } else if self.lo.cmp_val(&c) == Ordering::Greater {
            Ordering::Greater
        } else {
            Ordering::Equal
        }
    }
    pub fn clamp_zero_to_one(&self) -> Iv {
        let zero = dyadic_iv_zero();
        let one = dyadic_iv_one();
        let lo = if self.lo.cmp_val(&zero) == Ordering::Less { zero.clone() } else { self.lo.clone() };
        let hi = if self.hi.cmp_val(&one) == Ordering::Greater { one } else { self.hi.clone() };
        if lo.cmp_val(&hi) == Ordering::Greater { Iv::new(self.lo.clone(), self.lo.clone()) } else { Iv::new(lo, hi) }
    }
    pub fn to_json_fields(&self) -> String {
        format!("{{\"lo\":\"{}\",\"hi\":\"{}\",\"lo_f64\":{},\"hi_f64\":{}}}",
            self.lo.to_sci(Round::Down),
            self.hi.to_sci(Round::Up),
            fmt_f64(self.lo.to_f64()),
            fmt_f64(self.hi.to_f64()))
    }
}

fn dyadic_iv_zero() -> Dyadic {
    Dyadic::zero()
}
fn dyadic_iv_one() -> Dyadic {
    Dyadic::one()
}

pub fn fmt_f64(x: f64) -> String {
    if !x.is_finite() {
        return "null".to_string();
    }
    let s = format!("{:.12e}", x);
    // keep valid JSON number
    s
}

// ln(2) interval computed once by the atanh series ln2 = 2 sum_{k>=0} (1/3)^(2k+1)/(2k+1)
pub fn ln2_interval() -> Iv {
    let z = Iv::new(
        Dyadic::one().div_by(&Dyadic::from_i128(3), Round::Down),
        Dyadic::one().div_by(&Dyadic::from_i128(3), Round::Up),
    );
    ln_from_z(&z)
}

fn ln_from_z(z: &Iv) -> Iv {
    // ln relation uses 2*atanh(z); caller supplies z = (x-1)/(x+1)
    let mut sum = z.clone();
    let z2 = z.mul(z);
    let mut term = z.clone();
    let terms: u32 = 72;
    for n in 1..=terms {
        term = term.mul(&z2);
        let denom = 2 * n + 1;
        let t = term.div_small(denom);
        // series terms are nonnegative for z>=0; keep outward accumulation
        sum = sum.add(&t);
    }
    let mut res = sum.mul_small(2);
    // conservative tail bound: 2 * z^(2*(terms+1)+1) / ((2*terms+3)*(1-z^2))
    // z <= 1/3 for all x in [1,2); use rational bound 2*(1/3)^(2*terms+3)/((2*terms+3)*(8/9))
    let mut tail = Iv::new(
        Dyadic::one().div_by(&Dyadic::from_i128(3), Round::Down),
        Dyadic::one().div_by(&Dyadic::from_i128(3), Round::Up),
    );
    let z2b = tail.mul(&tail);
    for _ in 0..(2 * terms + 3) {
        tail = tail.mul(&z2b);
    }
    tail = tail.mul_small(2);
    tail = tail.div_small(2 * terms + 3);
    // divide by (1 - 1/9) = 8/9 -> multiply by 9/8
    tail = tail.mul(&Iv::from_i128(9)).div_small(8);
    res = res.add(&tail);
    res
}

// Enclosure of ln(x) for exact positive dyadic x.
pub fn ln_point(x: &Dyadic) -> Iv {
    assert!(x.signum() > 0, "ln of non-positive");
    let bl = x.m.bit_len() as i32;
    let k = bl - 1 + x.exp;
    // m = x / 2^k in [1,2)
    let m = Dyadic::from_big(x.m.clone(), x.exp - k);
    let ln2 = ln2_interval();
    let k_iv = Iv::from_i128(k as i128).mul(&ln2);
    // z = (m - 1)/(m + 1), m in [1,2)
    let one = Dyadic::one();
    let num_lo = m.sub_exact(&one).round(Round::Down);
    let num_hi = m.sub_exact(&one).round(Round::Up);
    let den_lo = m.add_exact(&one).round(Round::Down);
    let den_hi = m.add_exact(&one).round(Round::Up);
    let z = Iv::new(
        num_lo.div_by(&den_hi, Round::Down),
        num_hi.div_by(&den_lo, Round::Up),
    );
    let ln_m = ln_from_z(&z);
    k_iv.add(&ln_m)
}

pub fn ln_interval(x: &Iv) -> Iv {
    assert!(x.lo.signum() > 0, "ln of interval touching non-positive");
    let a = ln_point(&x.lo);
    let b = ln_point(&x.hi);
    Iv::new(a.lo, b.hi)
}

// sqrt(n) enclosure for nonnegative integer n
pub fn sqrt_int(n: u64) -> Iv {
    if n == 0 {
        return Iv::zero();
    }
    let k: u32 = PREC / 2 + 2;
    let shifted = Big::from_i128(n as i128).shl(2 * k);
    // integer sqrt via Newton on Big
    let mut x = Big::one().shl(((shifted.bit_len() + 1) / 2).max(1));
    loop {
        // y = (x + n/x)/2
        let (q, _) = Big::divmod_abs(&shifted, &x);
        let y = x.add(&q).shr(1);
        if y.cmp_signed(&x) != Ordering::Less {
            break;
        }
        x = y;
    }
    // x^2 <= shifted < (x+1)^2
    let sq = x.mul(&x);
    let exact = sq.cmp_signed(&shifted) == Ordering::Equal;
    let lo = Dyadic::from_big(x.clone(), -(k as i32)).round(Round::Down);
    let hi = if exact {
        lo.clone()
    } else {
        Dyadic::from_big(x.add(&Big::one()), -(k as i32)).round(Round::Up)
    };
    Iv::new(lo, hi)
}

// OLS regression y = intercept + slope*x with interval enclosures.
pub struct Regression {
    pub slope: Iv,
    pub intercept: Iv,
    pub r2: Iv,
    pub sxx: Iv,
    pub syy: Iv,
    pub sxy: Iv,
}

pub fn linreg(xs: &[Iv], ys: &[Iv]) -> Regression {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as u32;
    let mut sx = Iv::zero();
    let mut sy = Iv::zero();
    for i in 0..xs.len() {
        sx = sx.add(&xs[i]);
        sy = sy.add(&ys[i]);
    }
    let mx = sx.div_small(n);
    let my = sy.div_small(n);
    let mut sxx = Iv::zero();
    let mut syy = Iv::zero();
    let mut sxy = Iv::zero();
    for i in 0..xs.len() {
        let dx = xs[i].sub(&mx);
        let dy = ys[i].sub(&my);
        sxx = sxx.add(&dx.square());
        syy = syy.add(&dy.square());
        sxy = sxy.add(&dx.mul(&dy));
    }
    let slope = sxy.div_pos(&sxx);
    let intercept = my.sub(&slope.mul(&mx));
    let denom = sxx.mul(&syy);
    let r2 = if denom.lo.signum() > 0 {
        let s2 = sxy.square();
        s2.div_pos(&denom).clamp_zero_to_one()
    } else {
        Iv::from_i128(0)
    };
    Regression { slope, intercept, r2, sxx, syy, sxy }
}

// ---------------------------------------------------------------------------
// Shared exact-backend extensions for the orbit-rev certified stack.
// Everything below is outward-rounded: an interval result always encloses the
// exact real result for every input in the operand intervals.  Fallible
// variants return Err on invalid intervals, division by zero, and domain
// errors so callers can fail closed without relying on a panic.
// ---------------------------------------------------------------------------

fn pow10_big(n: u32) -> Big {
    let mut p = Big::one();
    for _ in 0..n {
        p = p.mul_u32(10);
    }
    p
}

fn isqrt_big(a: &Big) -> Big {
    if a.is_zero() {
        return Big::zero();
    }
    let n = a.bit_len();
    let mut x = Big::one().shl((n + 1) / 2);
    loop {
        let (q, _) = Big::divmod_abs(a, &x);
        let s = x.add(&q);
        let y = s.shr(1);
        if y.cmp_signed(&x) != Ordering::Less {
            break;
        }
        x = y;
    }
    loop {
        let sq = x.mul(&x);
        if sq.cmp_signed(a) != Ordering::Greater {
            break;
        }
        x = x.sub(&Big::one());
    }
    loop {
        let xp = x.add(&Big::one());
        let sq = xp.mul(&xp);
        if sq.cmp_signed(a) == Ordering::Greater {
            break;
        }
        x = xp;
    }
    x
}

impl Dyadic {
    pub fn scale_pow2(&self, delta: i32) -> Dyadic {
        if self.is_zero() {
            return Dyadic::zero();
        }
        Dyadic { m: self.m.clone(), exp: self.exp + delta }
    }

    pub fn neg_exact(&self) -> Dyadic {
        if self.is_zero() {
            Dyadic::zero()
        } else {
            Dyadic { m: self.m.neg(), exp: self.exp }
        }
    }

    pub fn abs_exact(&self) -> Dyadic {
        if self.is_neg() {
            self.neg_exact()
        } else {
            self.clone()
        }
    }

    // Exact conversion from an IEEE-754 f64 (f64 values are dyadic).
    pub fn from_f64(x: f64) -> Result<Dyadic, String> {
        if x.is_nan() || x.is_infinite() {
            return Err("non-finite f64 cannot become a Dyadic".into());
        }
        if x == 0.0 {
            return Ok(Dyadic::zero());
        }
        let bits = x.to_bits();
        let neg = (bits >> 63) != 0;
        let exp_bits = ((bits >> 52) & 0x7ff) as i32;
        let frac = bits & ((1u64 << 52) - 1);
        let (mant, exp) = if exp_bits == 0 {
            (frac, -1022 - 52)
        } else {
            (frac | (1u64 << 52), exp_bits - 1023 - 52)
        };
        let mut m = Big::from_i128(mant as i128);
        if neg {
            m = m.neg();
        }
        Ok(Dyadic::from_big(m, exp))
    }

    pub fn to_f64_exact(&self) -> f64 {
        self.to_f64()
    }
}

/// Parse a decimal string (optional sign, decimal point, optional exponent)
/// into a tight outward-rounded interval. Returns Err on malformed input.
pub fn parse_decimal_iv(s: &str) -> Result<Iv, String> {
    let t = s.trim();
    if t.is_empty() {
        return Err("empty decimal string".into());
    }
    let mut rest = t;
    let mut neg = false;
    if let Some(r) = rest.strip_prefix('-') {
        neg = true;
        rest = r;
    } else if let Some(r) = rest.strip_prefix('+') {
        rest = r;
    }
    let mut mant_part = rest;
    let mut exp_part: Option<&str> = None;
    if let Some(pos) = rest.find(['e', 'E']) {
        mant_part = &rest[..pos];
        exp_part = Some(&rest[pos + 1..]);
    }
    let exp10: i64 = match exp_part {
        Some(e) => e.parse::<i64>().map_err(|_| "invalid decimal exponent".to_string())?,
        None => 0,
    };
    if exp10.abs() > 100_000 {
        return Err("decimal exponent out of range".into());
    }
    let mut digits = String::new();
    let mut frac_digits: i64 = 0;
    let mut seen_dot = false;
    let mut seen_digit = false;
    for ch in mant_part.chars() {
        if ch.is_ascii_digit() {
            digits.push(ch);
            seen_digit = true;
            if seen_dot {
                frac_digits += 1;
            }
        } else if ch == '.' && !seen_dot {
            seen_dot = true;
        } else {
            return Err(format!("invalid decimal character '{}' in '{}'", ch, s));
        }
    }
    if !seen_digit {
        return Err(format!("decimal string '{}' has no digits", s));
    }
    let mut m = Big::zero();
    for b in digits.bytes() {
        m = m.mul_u32(10);
        let d = (b - b'0') as i128;
        if d != 0 {
            m = m.add(&Big::from_i128(d));
        }
    }
    if neg && !m.is_zero() {
        m = m.neg();
    }
    if m.is_zero() {
        return Ok(Iv::zero());
    }
    let k: i64 = frac_digits - exp10; // value = m / 10^k
    if k.abs() > 100_000 {
        return Err("decimal scale out of range".into());
    }
    if k <= 0 {
        let mult = pow10_big((-k) as u32);
        let m2 = m.mul(&mult);
        return Ok(Iv::point(Dyadic::from_big(m2, 0)));
    }
    let den = Dyadic::from_big(pow10_big(k as u32), 0);
    let num = Dyadic::from_big(m, 0);
    let lo = num.div_by(&den, Round::Down);
    let hi = num.div_by(&den, Round::Up);
    Ok(Iv::new(lo, hi))
}

/// Square root enclosure for a nonnegative dyadic point. The returned
/// interval is outward-rounded at PREC significant bits.
pub fn sqrt_point_iv(x: &Dyadic) -> Result<Iv, String> {
    if x.signum() < 0 {
        return Err("sqrt of negative dyadic".into());
    }
    if x.is_zero() {
        return Ok(Iv::zero());
    }
    let mut m = if x.m.is_neg() { x.m.neg() } else { x.m.clone() };
    let mut e = x.exp;
    if e % 2 != 0 {
        m = m.shl(1);
        e -= 1;
    }
    let k_bits: u32 = PREC + 8;
    let a = m.shl(2 * k_bits);
    let root = isqrt_big(&a);
    let exact = root.mul(&root).cmp_signed(&a) == Ordering::Equal;
    let exp_out = e / 2 - k_bits as i32;
    let lo = Dyadic::from_big(root.clone(), exp_out).round(Round::Down);
    let hi = if exact {
        lo.clone()
    } else {
        Dyadic::from_big(root.add(&Big::one()), exp_out).round(Round::Up)
    };
    Ok(Iv::new(lo, hi))
}

pub fn sqrt_interval(x: &Iv) -> Result<Iv, String> {
    if x.lo.signum() < 0 {
        return Err("sqrt of interval with negative lower endpoint".into());
    }
    if x.lo.cmp_val(&x.hi) == Ordering::Greater {
        return Err("invalid interval".into());
    }
    let lo = sqrt_point_iv(&x.lo)?.lo;
    let hi = sqrt_point_iv(&x.hi)?.hi;
    Ok(Iv::new(lo, hi))
}

impl Iv {
    pub fn try_new(lo: Dyadic, hi: Dyadic) -> Result<Iv, String> {
        if lo.cmp_val(&hi) == Ordering::Greater {
            return Err("invalid interval: lo > hi".into());
        }
        Ok(Iv { lo, hi })
    }

    pub fn scale_pow2(&self, delta: i32) -> Iv {
        Iv { lo: self.lo.scale_pow2(delta), hi: self.hi.scale_pow2(delta) }
    }

    pub fn abs(&self) -> Iv {
        if self.lo.signum() >= 0 {
            self.clone()
        } else if self.hi.signum() <= 0 {
            Iv::new(self.hi.neg_exact(), self.lo.neg_exact())
        } else {
            let a = self.lo.abs_exact();
            let b = self.hi.abs_exact();
            let mx = if a.cmp_val(&b) == Ordering::Greater { a } else { b };
            Iv::new(Dyadic::zero(), mx)
        }
    }

    pub fn max_abs_dyadic(&self) -> Dyadic {
        let a = self.lo.abs_exact();
        let b = self.hi.abs_exact();
        if a.cmp_val(&b) == Ordering::Greater { a } else { b }
    }

    pub fn width_upper(&self) -> Dyadic {
        self.hi.sub_exact(&self.lo).round(Round::Up)
    }

    pub fn width_f64(&self) -> f64 {
        self.width_upper().to_f64()
    }

    pub fn mid_lower(&self) -> Dyadic {
        let sum = self.lo.add_exact(&self.hi).round(Round::Down);
        sum.div_by_u32(2, Round::Down)
    }

    pub fn contains(&self, other: &Iv) -> bool {
        self.lo.cmp_val(&other.lo) != Ordering::Greater
            && self.hi.cmp_val(&other.hi) != Ordering::Less
    }

    pub fn contains_point(&self, x: &Dyadic) -> bool {
        self.lo.cmp_val(x) != Ordering::Greater && self.hi.cmp_val(x) != Ordering::Less
    }

    pub fn disjoint(&self, other: &Iv) -> bool {
        self.hi.cmp_val(&other.lo) == Ordering::Less
            || other.hi.cmp_val(&self.lo) == Ordering::Less
    }

    pub fn intersect(&self, other: &Iv) -> Result<Iv, String> {
        let lo = if self.lo.cmp_val(&other.lo) == Ordering::Greater {
            self.lo.clone()
        } else {
            other.lo.clone()
        };
        let hi = if self.hi.cmp_val(&other.hi) == Ordering::Less {
            self.hi.clone()
        } else {
            other.hi.clone()
        };
        Iv::try_new(lo, hi)
    }

    pub fn try_div_pos(&self, other: &Iv) -> Result<Iv, String> {
        if other.lo.signum() <= 0 {
            return Err("interval division by non-positive denominator".into());
        }
        Ok(self.div_pos(other))
    }

    pub fn try_sqrt(&self) -> Result<Iv, String> {
        sqrt_interval(self)
    }

    pub fn sqrt(&self) -> Iv {
        sqrt_interval(self).expect("sqrt domain error")
    }

    pub fn from_decimal(s: &str) -> Result<Iv, String> {
        parse_decimal_iv(s)
    }

    pub fn from_f64(x: f64) -> Result<Iv, String> {
        Ok(Iv::point(Dyadic::from_f64(x)?))
    }

    pub fn to_f64_bounds(&self) -> (f64, f64) {
        (self.lo.to_f64(), self.hi.to_f64())
    }

    pub fn exp(&self) -> Iv {
        exp_interval(self).expect("exp domain error")
    }

    pub fn ln(&self) -> Iv {
        if self.lo.signum() <= 0 {
            panic!("ln domain error");
        }
        ln_interval(self)
    }

    pub fn sin(&self) -> Iv {
        sin_interval(self).expect("sin domain error")
    }

    pub fn cos(&self) -> Iv {
        cos_interval(self).expect("cos domain error")
    }
}

const PI_DECIMAL: &str = "3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170679";

pub fn pi_interval() -> Iv {
    use std::sync::OnceLock;
    static PI: OnceLock<Iv> = OnceLock::new();
    PI.get_or_init(|| parse_decimal_iv(PI_DECIMAL).expect("pi constant parse"))
        .clone()
}

fn clamp_unit(v: Iv) -> Result<Iv, String> {
    let neg_one = Dyadic::from_i128(-1);
    let one = Dyadic::one();
    let lo = if v.lo.cmp_val(&neg_one) == Ordering::Less {
        neg_one
    } else {
        v.lo
    };
    let hi = if v.hi.cmp_val(&one) == Ordering::Greater {
        one
    } else {
        v.hi
    };
    Iv::try_new(lo, hi)
}

/// Enclosure of exp(x) for a dyadic point x. Range reduction by ln(2) with
/// an exact outward-rounded series and a rigorous Taylor tail bound.
pub fn exp_point_iv(x: &Dyadic) -> Result<Iv, String> {
    let xf = x.to_f64();
    if !xf.is_finite() || xf.abs() > 1.0e4 {
        return Err("exp argument out of supported range".into());
    }
    let k = (xf / std::f64::consts::LN_2).round() as i32;
    let ln2 = ln2_interval();
    let k_iv = Iv::from_i128(k as i128).mul(&ln2);
    let r = Iv::point(x.clone()).sub(&k_iv);
    let r_abs = r.max_abs_dyadic();
    if r_abs.to_f64() > 0.6 {
        return Err("exp range reduction failed".into());
    }
    let terms: u32 = 48;
    let mut sum = Iv::one();
    let mut term = Iv::one();
    for n in 1..=terms {
        term = term.mul(&r).div_small(n);
        sum = sum.add(&term);
    }
    let r_iv = Iv::point(r_abs);
    let mut pow = Iv::one();
    for _ in 0..(terms + 1) {
        pow = pow.mul(&r_iv);
    }
    let mut fact = Big::one();
    for i in 2..=(terms + 1) {
        fact = fact.mul_u32(i);
    }
    let fact_iv = Iv::point(Dyadic::from_big(fact, 0));
    let tail0 = pow.div_pos(&fact_iv);
    let denom = Iv::one().sub(&r_iv.div_small(terms + 2));
    if denom.lo.signum() <= 0 {
        return Err("exp tail denominator not positive".into());
    }
    let tail = tail0.div_pos(&denom);
    let tail_hi = tail.hi.round(Round::Up);
    let lo = sum.lo.sub_exact(&tail_hi).round(Round::Down);
    let hi = sum.hi.add_exact(&tail_hi).round(Round::Up);
    let exp_r = Iv::new(lo, hi);
    Ok(exp_r.scale_pow2(k))
}

pub fn exp_interval(x: &Iv) -> Result<Iv, String> {
    if x.lo.cmp_val(&x.hi) == Ordering::Greater {
        return Err("invalid interval".into());
    }
    if x.lo.cmp_val(&x.hi) == Ordering::Equal {
        return exp_point_iv(&x.lo);
    }
    let lo = exp_point_iv(&x.lo)?.lo;
    let hi = exp_point_iv(&x.hi)?.hi;
    Iv::try_new(lo, hi)
}

fn trig_reduce(x: &Dyadic) -> Result<(i64, Iv), String> {
    let xf = x.to_f64();
    if !xf.is_finite() || xf.abs() > 1.0e9 {
        return Err("trig argument out of supported range".into());
    }
    let half_pi = pi_interval().div_small(2);
    let k = (xf / std::f64::consts::FRAC_PI_2).round() as i64;
    let k_iv = Iv::from_i128(k as i128).mul(&half_pi);
    let r = Iv::point(x.clone()).sub(&k_iv);
    if r.max_abs_dyadic().to_f64() > 0.9 {
        return Err("trig range reduction failed".into());
    }
    Ok((k, r))
}

fn trig_series_tail(r_abs: &Dyadic, power: u32, fact_max: u32) -> Result<Dyadic, String> {
    if r_abs.to_f64() > 1.0 {
        return Err("trig series radius exceeded".into());
    }
    let r_iv = Iv::point(r_abs.clone());
    let mut pow = Iv::one();
    for _ in 0..power {
        pow = pow.mul(&r_iv);
    }
    let mut fact = Big::one();
    for i in 2..=fact_max {
        fact = fact.mul_u32(i);
    }
    let fact_iv = Iv::point(Dyadic::from_big(fact, 0));
    let tail = pow.div_pos(&fact_iv);
    Ok(tail.hi.round(Round::Up))
}

fn sin_series(r: &Iv) -> Result<Iv, String> {
    let terms: u32 = 24;
    let r2 = r.square();
    let mut term = r.clone();
    let mut sum = r.clone();
    for n in 1..=terms {
        let c = 2 * n;
        term = term.mul(&r2).div_small(c * (c + 1));
        term = Iv::new(term.hi.neg_exact().round(Round::Down), term.lo.neg_exact().round(Round::Up));
        sum = sum.add(&term);
    }
    let tail = trig_series_tail(&r.max_abs_dyadic(), 2 * terms + 3, 2 * terms + 3)?;
    let lo = sum.lo.sub_exact(&tail).round(Round::Down);
    let hi = sum.hi.add_exact(&tail).round(Round::Up);
    Ok(Iv::new(lo, hi))
}

fn cos_series(r: &Iv) -> Result<Iv, String> {
    let terms: u32 = 24;
    let r2 = r.square();
    let mut term = Iv::one();
    let mut sum = Iv::one();
    for n in 1..=terms {
        let c = 2 * n;
        term = term.mul(&r2).div_small((c - 1) * c);
        term = Iv::new(term.hi.neg_exact().round(Round::Down), term.lo.neg_exact().round(Round::Up));
        sum = sum.add(&term);
    }
    let tail = trig_series_tail(&r.max_abs_dyadic(), 2 * terms + 2, 2 * terms + 2)?;
    let lo = sum.lo.sub_exact(&tail).round(Round::Down);
    let hi = sum.hi.add_exact(&tail).round(Round::Up);
    Ok(Iv::new(lo, hi))
}

fn neg_iv(v: &Iv) -> Iv {
    Iv::new(v.hi.neg_exact().round(Round::Down), v.lo.neg_exact().round(Round::Up))
}

pub fn sin_point_iv(x: &Dyadic) -> Result<Iv, String> {
    let (k, r) = trig_reduce(x)?;
    let q = k.rem_euclid(4);
    let s = sin_series(&r)?;
    let c = cos_series(&r)?;
    match q {
        0 => Ok(s),
        1 => Ok(c),
        2 => Ok(neg_iv(&s)),
        _ => Ok(neg_iv(&c)),
    }
}

pub fn cos_point_iv(x: &Dyadic) -> Result<Iv, String> {
    let (k, r) = trig_reduce(x)?;
    let q = k.rem_euclid(4);
    let s = sin_series(&r)?;
    let c = cos_series(&r)?;
    match q {
        0 => Ok(c),
        1 => Ok(neg_iv(&s)),
        2 => Ok(neg_iv(&c)),
        _ => Ok(s),
    }
}

// Interval sin/cos: evaluate at the midpoint and widen by the interval
// half-width (|sin'|<=1, |cos'|<=1), then clamp to [-1, 1]. Rigorous for
// any finite interval; tight for narrow intervals.
pub fn sin_interval(x: &Iv) -> Result<Iv, String> {
    if x.lo.cmp_val(&x.hi) == Ordering::Greater {
        return Err("invalid interval".into());
    }
    if x.lo.cmp_val(&x.hi) == Ordering::Equal {
        return sin_point_iv(&x.lo);
    }
    let mid = x.mid_lower();
    let h = x.hi.sub_exact(&mid).round(Round::Up);
    let s = sin_point_iv(&mid)?;
    let lo = s.lo.sub_exact(&h).round(Round::Down);
    let hi = s.hi.add_exact(&h).round(Round::Up);
    clamp_unit(Iv::new(lo, hi))
}

pub fn cos_interval(x: &Iv) -> Result<Iv, String> {
    if x.lo.cmp_val(&x.hi) == Ordering::Greater {
        return Err("invalid interval".into());
    }
    if x.lo.cmp_val(&x.hi) == Ordering::Equal {
        return cos_point_iv(&x.lo);
    }
    let mid = x.mid_lower();
    let h = x.hi.sub_exact(&mid).round(Round::Up);
    let c = cos_point_iv(&mid)?;
    let lo = c.lo.sub_exact(&h).round(Round::Down);
    let hi = c.hi.add_exact(&h).round(Round::Up);
    clamp_unit(Iv::new(lo, hi))
}

/// Minimal exact interval dual number for forward automatic differentiation:
/// v is the value enclosure and d is the derivative enclosure.
#[derive(Clone, Debug)]
pub struct DualIv {
    pub v: Iv,
    pub d: Iv,
}

impl DualIv {
    pub fn new(v: Iv, d: Iv) -> DualIv {
        DualIv { v, d }
    }
    pub fn constant(v: Iv) -> DualIv {
        DualIv { v, d: Iv::zero() }
    }
    pub fn variable(v: Iv) -> DualIv {
        DualIv { v, d: Iv::one() }
    }
    pub fn add(&self, o: &DualIv) -> DualIv {
        DualIv { v: self.v.add(&o.v), d: self.d.add(&o.d) }
    }
    pub fn sub(&self, o: &DualIv) -> DualIv {
        DualIv { v: self.v.sub(&o.v), d: self.d.sub(&o.d) }
    }
    pub fn neg(&self) -> DualIv {
        DualIv { v: neg_iv(&self.v), d: neg_iv(&self.d) }
    }
    pub fn mul(&self, o: &DualIv) -> DualIv {
        DualIv {
            v: self.v.mul(&o.v),
            d: self.d.mul(&o.v).add(&self.v.mul(&o.d)),
        }
    }
    pub fn div_pos(&self, o: &DualIv) -> Result<DualIv, String> {
        if o.v.lo.signum() <= 0 {
            return Err("dual division by non-positive interval".into());
        }
        let v = self.v.div_pos(&o.v);
        let num = self.d.mul(&o.v).sub(&self.v.mul(&o.d));
        let den = o.v.square();
        let d = num.div_pos(&den);
        Ok(DualIv { v, d })
    }
    pub fn sqrt(&self) -> Result<DualIv, String> {
        let v = sqrt_interval(&self.v)?;
        let denom = v.mul_small(2);
        if denom.lo.signum() <= 0 {
            return Err("dual sqrt derivative undefined at zero".into());
        }
        Ok(DualIv { v, d: self.d.div_pos(&denom) })
    }
}

