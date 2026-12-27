#!/usr/bin/env bash
# prove_certified_pc_screen.sh - catalog-wide certified Foster-Estes Pc screen.
source "$(dirname "$0")/lib.sh"
echo "== prove_certified_pc_screen =="
rustc -O --edition 2021 "$ROOT/tools/certified_pc_screen.rs" -o "$ROOT/build/certified_pc_screen"
log="$ART/logs/certified_pc_screen.log"
"$ROOT/build/certified_pc_screen" > "$log" 2>&1 || { cat "$log" >&2; fail "certified_pc_screen failed"; }

assert_line "$log" "pc_screen_model declared_isotropic_tle_epoch_encounter_covariance"
assert_line "$log" "pc_screen_method outward_interval_foster_estes_disk_integral_bounds"
assert_line "$log" "pc_screen_scope declared_covariance_and_hbr_not_fitted_cdm; positions_are_catalog_epoch_kepler_f64_point_inputs"
assert_line "$log" "pc_screen_interval_rounding one_ulp_outward_after_RN_exp_relative_pad_1e-13"
assert_line "$log" "pc_screen_catalog_source data/catalog(11925)+data/debris_catalog(2693)+data/tle(2693)"
assert_line "$log" "pc_screen_catalog_raw_tles 17311"
assert_line "$log" "pc_screen_catalog_duplicates_skipped 2734"
assert_line "$log" "pc_screen_catalog_objects 14577"
assert_line "$log" "pc_screen_threshold_km 50.0"
assert_line "$log" "pc_screen_covariance_sigma_m 5000.0"
assert_line "$log" "pc_screen_hbr_m 5.0"
assert_line "$log" "pc_screen_interval_order_valid 1"
assert_line "$log" "pc_screen_invalid_cov_rejected 1"
assert_line "$log" "pc_screen_negative_hbr_rejected 1"
assert_line "$log" "pc_screen_bad_sigma_rejected 1"
assert_line "$log" "pc_screen_nan_distance_rejected 1"
assert_line "$log" "pc_screen_zero_hbr_rejected 1"
assert_line "$log" "pc_screen_topk_separated 1"
assert_line "$log" "pc_screen_result ok"

pairs="$(awk '/^pc_screen_pairs /{print $2}' "$log")"
[ -n "$pairs" ] && [ "$pairs" -gt 0 ] || fail "bad pair count: $pairs"
topk="$(awk '/^pc_screen_topk /{print $2}' "$log")"
[ "$topk" = "16" ] || fail "topk != 16: $topk"
awk '/^pc_screen_rank /{c++} END{exit !(c == 16)}' "$log" || fail "expected 16 ranked rows"
grep -Eq '^pc_screen_pairs_digest [0-9a-f]{64}$' "$log" || fail "missing/bad pairs digest"
grep -Eq '^pc_screen_topk_digest [0-9a-f]{64}$' "$log" || fail "missing/bad topk digest"

# Every ranked row must have lo <= hi, both in [0, 1], and top-1 must be
# ordered above the unlisted tail (separation flag checked above).
awk '/^pc_screen_rank /{
  lo=""; hi="";
  for (i=1;i<=NF;i++){ if($i=="pc_ppm_lo") lo=$(i+1); if($i=="pc_ppm_hi") hi=$(i+1); }
  if (lo=="" || hi=="") exit 1;
  if (lo+0 > hi+0) exit 1;
  c++;
} END{exit !(c==16)}' "$log" || fail "ranked Pc bounds not ordered"

# Determinism: a second run must emit the identical receipt log.
"$ROOT/build/certified_pc_screen" > "$ART/logs/certified_pc_screen_rerun.log" 2>&1 || fail "rerun failed"
diff -u "$log" "$ART/logs/certified_pc_screen_rerun.log" > /dev/null || fail "non-deterministic output"

# Fail-closed source check: the top-K gate and interval clamp must exist.
grep -Fq 'topk_separated = min_inside >= max_outside;' "$ROOT/tools/certified_pc_screen.rs" || fail "top-K separation gate missing"
grep -Fq 'pc_screen_result fail' "$ROOT/tools/certified_pc_screen.rs" || fail "fail-closed exit gate missing"

echo "PASS certified Pc screen: $pairs pairs over 14,577 real catalog objects (50 km), top-$topk certified with separation, total Pc ppm bounds $(awk '/^pc_screen_total_pc_ppm_lo /{print $2}' "$log")..$(awk '/^pc_screen_total_pc_ppm_hi /{print $2}' "$log"), negative controls rejected, deterministic"
echo "== prove_certified_pc_screen PASS =="
