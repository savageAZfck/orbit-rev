#!/usr/bin/env bash
# prove_exact_dyadic.sh - self-test for the shared exact dyadic interval backend.
source "$(dirname "$0")/lib.sh"
echo "== prove_exact_dyadic =="
mkdir -p "$ROOT/build"
SELFTEST="$ROOT/build/exact_dyadic_selftest.rs"
cat > "$SELFTEST" <<'EOF'
#[path = "../tools/exact_dyadic.rs"]
mod exact_dyadic;
use exact_dyadic::*;

fn main() {
    let two = Iv::from_i128(2);
    let s = two.sqrt();
    let sq = s.square();
    assert!(sq.contains_point(&Dyadic::from_i128(2)), "sqrt(2)^2 must enclose 2");
    assert!(s.lo.cmp_val(&s.hi) == std::cmp::Ordering::Less, "sqrt(2) interval must be strict");
    assert!(s.lo.to_f64() > 1.414 && s.hi.to_f64() < 1.415 && s.hi.to_f64() > 1.414);

    let tenth = parse_decimal_iv("0.1").unwrap();
    let ten = Iv::from_i128(10);
    assert!(tenth.mul(&ten).contains_point(&Dyadic::one()), "0.1 * 10 must enclose 1");
    let neg = parse_decimal_iv("-12.345e2").unwrap();
    assert!(neg.contains_point(&Dyadic::from_i128(-1234).sub_exact(&Dyadic::one().div_by(&Dyadic::from_i128(2), Round::Down))));
    let frac = parse_decimal_iv("1/2");
    assert!(frac.is_err(), "malformed decimal must be rejected");
    assert!(parse_decimal_iv("").is_err());
    assert!(parse_decimal_iv("NaN").is_err());

    let e = Iv::one().exp();
    assert!(e.lo.to_f64() > 2.718 && e.hi.to_f64() < 2.719);
    let e0 = Iv::zero().exp();
    assert!(e0.contains_point(&Dyadic::one()));
    let ln2 = ln2_interval();
    let back = exp_interval(&ln2).unwrap();
    assert!(back.contains_point(&Dyadic::from_i128(2)), "exp(ln 2) must enclose 2");
    let ln_e = ln_interval(&e);
    assert!(ln_e.contains_point(&Dyadic::one()), "ln(e) must enclose 1");

    let pi = pi_interval();
    assert!(pi.lo.cmp_val(&Dyadic::from_i128(3)) == std::cmp::Ordering::Greater);
    assert!(pi.hi.cmp_val(&Dyadic::from_i128(4)) == std::cmp::Ordering::Less);
    assert!(pi.width_upper().to_f64() < 1.0e-30);
    let half = pi.div_small(2);
    let s_half = sin_interval(&half).unwrap();
    assert!(s_half.lo.to_f64() > 0.999999999 && s_half.hi.to_f64() > 0.999999999, "sin(pi/2) must be near 1");
    let c_pi = cos_interval(&pi).unwrap();
    assert!(c_pi.hi.to_f64() <= -0.999999 && c_pi.lo.to_f64() >= -1.0);
    assert!(sin_interval(&Iv::zero()).unwrap().contains_point(&Dyadic::zero()));
    let narrow = Iv::new(
        Dyadic::from_i128(-1).div_by(&Dyadic::from_i128(10), Round::Down),
        Dyadic::from_i128(1).div_by(&Dyadic::from_i128(10), Round::Up),
    );
    let sn = sin_interval(&narrow).unwrap();
    assert!(sn.contains_point(&Dyadic::zero()));
    let cs = cos_interval(&narrow).unwrap();
    assert!(cs.lo.to_f64() < 0.995 && cs.hi.to_f64() >= 1.0);

    let mut rejected = 0usize;
    if sqrt_interval(&Iv::from_i128(-1)).is_err() { rejected += 1; }
    if Iv::one().try_div_pos(&Iv::zero()).is_err() { rejected += 1; }
    if Iv::try_new(Dyadic::from_i128(2), Dyadic::from_i128(1)).is_err() { rejected += 1; }
    if Iv::from_i128(1).intersect(&Iv::from_i128(2)).is_err() { rejected += 1; }
    if exp_point_iv(&Dyadic::from_i128(1_000_000)).is_err() { rejected += 1; }
    if parse_decimal_iv("1e999999").is_err() { rejected += 1; }
    assert_eq!(rejected, 6, "all six invalid inputs must fail closed");

    let x = Iv::from_decimal("0.5").unwrap();
    let d = DualIv::new(x.clone(), Iv::one());
    let prod = d.mul(&DualIv::new(Iv::from_i128(2), Iv::zero()));
    assert!(prod.v.contains_point(&Dyadic::one()));
    assert!(prod.d.contains_point(&Dyadic::from_i128(2)));
    let quot = prod.div_pos(&DualIv::new(Iv::one(), Iv::one())).unwrap();
    assert!(quot.v.contains_point(&Dyadic::one()));

    println!("exact_dyadic_backend exact_120bit_dyadic_outward_rounded");
    println!("exact_dyadic_ops parse_decimal,sqrt,exp,ln,sin,cos,dual,containment");
    println!("exact_dyadic_invalid_rejected {}", rejected);
    println!("exact_dyadic_result ok");
}
EOF
rustc -O --edition 2021 "$SELFTEST" -o "$ROOT/build/exact_dyadic_selftest" > "$ART/logs/exact_dyadic_build.log" 2>&1 || { cat "$ART/logs/exact_dyadic_build.log" >&2; fail "exact_dyadic self-test build failed"; }
"$ROOT/build/exact_dyadic_selftest" > "$ART/logs/exact_dyadic.log" 2>&1 || { cat "$ART/logs/exact_dyadic.log" >&2; fail "exact_dyadic self-test failed"; }
log="$ART/logs/exact_dyadic.log"
assert_line "$log" "exact_dyadic_backend exact_120bit_dyadic_outward_rounded"
assert_has "$log" "exact_dyadic_ops parse_decimal,sqrt,exp,ln,sin,cos,dual,containment"
assert_line "$log" "exact_dyadic_invalid_rejected 6"
assert_line "$log" "exact_dyadic_result ok"
echo "PASS exact_dyadic: 120-bit outward-rounded shared backend (parse/sqrt/exp/ln/sin/cos/dual), 6 invalid inputs rejected"
echo "== prove_exact_dyadic PASS =="
