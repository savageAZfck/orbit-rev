// interval.rs - shared outward-rounded f64 interval arithmetic.
//
// Every operation rounds each endpoint away from zero by one ulp after
// round-to-nearest, so an interval result always encloses the exact real
// result for all inputs in the operand intervals.  Shared by the certified
// orbit-rev proof tools so interval rounding is defined in one place.
//
// Build: included as `mod interval;` by each standalone tool.

#![allow(dead_code)]

pub fn next_up(x: f64) -> f64 {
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

pub fn next_down(x: f64) -> f64 {
    if x.is_nan() || x == f64::NEG_INFINITY {
        return x;
    }
    if x == 0.0 {
        return -f64::from_bits(1);
    }
    let bits = x.to_bits();
    if x > 0.0 {
        f64::from_bits(bits - 1)
    } else {
        f64::from_bits(bits + 1)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Iv {
    pub lo: f64,
    pub hi: f64,
}

impl Iv {
    pub fn new(lo: f64, hi: f64) -> Iv {
        assert!(
            lo.is_finite() && hi.is_finite() && lo <= hi,
            "bad interval [{lo}, {hi}]"
        );
        Iv { lo, hi }
    }

    /// Unchecked constructor for fail-closed invalid-interval propagation.
    pub fn raw(lo: f64, hi: f64) -> Iv {
        Iv { lo, hi }
    }

    pub fn nan() -> Iv {
        Iv {
            lo: f64::NAN,
            hi: f64::NAN,
        }
    }

    pub fn point(x: f64) -> Iv {
        assert!(x.is_finite(), "non-finite point interval");
        Iv { lo: x, hi: x }
    }

    pub fn pt(x: f64) -> Iv {
        Self::point(x)
    }

    pub fn zero() -> Iv {
        Iv { lo: 0.0, hi: 0.0 }
    }

    pub fn one() -> Iv {
        Iv { lo: 1.0, hi: 1.0 }
    }

    pub fn exact(x: f64) -> Iv {
        Iv { lo: x, hi: x }
    }

    pub fn from_decimal(s: &str) -> Result<Iv, String> {
        let x: f64 = s
            .trim()
            .parse()
            .map_err(|e| format!("invalid decimal '{s}': {e}"))?;
        if !x.is_finite() {
            return Err(format!("non-finite decimal '{s}'"));
        }
        Ok(Iv {
            lo: next_down(x),
            hi: next_up(x),
        })
    }

    pub fn decimal(s: &str) -> Iv {
        Self::from_decimal(s).expect("bad decimal literal")
    }

    pub fn ok(&self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
    }

    pub fn mid(&self) -> f64 {
        0.5 * (self.lo + self.hi)
    }

    pub fn width(&self) -> f64 {
        self.hi - self.lo
    }

    pub fn add(self, o: Iv) -> Iv {
        let lo_raw = self.lo + o.lo;
        let hi_raw = self.hi + o.hi;
        Iv {
            lo: if lo_raw == 0.0 { 0.0 } else { next_down(lo_raw) },
            hi: if hi_raw == 0.0 { 0.0 } else { next_up(hi_raw) },
        }
    }

    pub fn sub(self, o: Iv) -> Iv {
        let lo_raw = self.lo - o.hi;
        let hi_raw = self.hi - o.lo;
        Iv {
            lo: if lo_raw == 0.0 { 0.0 } else { next_down(lo_raw) },
            hi: if hi_raw == 0.0 { 0.0 } else { next_up(hi_raw) },
        }
    }

    pub fn neg(self) -> Iv {
        Iv {
            lo: -self.hi,
            hi: -self.lo,
        }
    }

    pub fn mul(self, o: Iv) -> Iv {
        if !self.ok() || !o.ok() {
            return Iv::nan();
        }
        let cands = [
            self.lo * o.lo,
            self.lo * o.hi,
            self.hi * o.lo,
            self.hi * o.hi,
        ];
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for c in cands {
            if c < lo {
                lo = c;
            }
            if c > hi {
                hi = c;
            }
        }
        Iv {
            lo: if lo == 0.0 { 0.0 } else { next_down(lo) },
            hi: if hi == 0.0 { 0.0 } else { next_up(hi) },
        }
    }

    pub fn scale(self, c: f64) -> Iv {
        self.mul(Iv::point(c))
    }

    pub fn div(self, o: Iv) -> Iv {
        if !self.ok() || !o.ok() {
            return Iv::nan();
        }
        assert!(
            o.lo > 0.0 || o.hi < 0.0,
            "interval division by interval containing zero: [{}, {}]",
            o.lo,
            o.hi
        );
        let cands = [
            self.lo / o.lo,
            self.lo / o.hi,
            self.hi / o.lo,
            self.hi / o.hi,
        ];
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for c in cands {
            if c < lo {
                lo = c;
            }
            if c > hi {
                hi = c;
            }
        }
        Iv {
            lo: if lo == 0.0 { 0.0 } else { next_down(lo) },
            hi: if hi == 0.0 { 0.0 } else { next_up(hi) },
        }
    }

    pub fn sqrt(self) -> Iv {
        assert!(self.ok(), "sqrt of invalid interval");
        assert!(self.hi >= 0.0, "sqrt of negative interval");
        let lo = if self.lo <= 0.0 {
            0.0
        } else {
            next_down(self.lo.sqrt())
        };
        let hi = if self.hi == 0.0 {
            0.0
        } else {
            next_up(self.hi.sqrt())
        };
        Iv { lo, hi }
    }

    pub fn sqr(self) -> Iv {
        self.mul(self)
    }

    pub fn abs(self) -> Iv {
        if self.lo >= 0.0 {
            self
        } else if self.hi <= 0.0 {
            Iv {
                lo: -self.hi,
                hi: -self.lo,
            }
        } else {
            Iv {
                lo: 0.0,
                hi: next_up(self.hi.max(-self.lo)),
            }
        }
    }

    pub fn contains(&self, x: f64) -> bool {
        self.lo <= x && x <= self.hi
    }

    pub fn disjoint(&self, b: &Iv) -> bool {
        self.hi < b.lo || b.hi < self.lo
    }

    pub fn max_abs(&self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }

    pub fn abs_hi(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }

    pub fn mul_nonneg_lo(self, o: Iv) -> f64 {
        let a = if self.lo <= 0.0 { 0.0 } else { next_down(self.lo) };
        let b = if o.lo <= 0.0 { 0.0 } else { next_down(o.lo) };
        let prod = a * b;
        if prod <= 0.0 {
            0.0
        } else {
            next_down(prod)
        }
    }

    pub fn mul_nonneg_hi(self, o: Iv) -> f64 {
        if self.hi <= 0.0 || o.hi <= 0.0 {
            return 0.0;
        }
        next_up(next_up(self.hi) * next_up(o.hi))
    }
}
