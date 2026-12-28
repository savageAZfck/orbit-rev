#!/usr/bin/env bash
# prove_recorded_od.sh - certified OD on real recorded SLR normal points.
source "$(dirname "$0")/lib.sh"
echo "== prove_recorded_od =="
mkdir -p "$ROOT/build"
rustc -O --edition 2021 "$ROOT/tools/recorded_od.rs" -o "$ROOT/build/recorded_od" \
  > "$ART/logs/recorded_od_build.log" 2>&1 || { cat "$ART/logs/recorded_od_build.log" >&2; fail "recorded_od build failed"; }
log="$ART/logs/recorded_od.log"
"$ROOT/build/recorded_od" > "$log" 2>&1 || { cat "$log" >&2; fail "recorded_od failed"; }
assert_line "$log" "recorded_od_model two_body_j2_interval_rk4_range_only"
assert_line "$log" "recorded_od_observations real_recorded_slr_normal_points_not_radar"
assert_line "$log" "recorded_od_data_sha256 f346bd7e5ba2bd187feee7dcf3300f19f67a6c278a0a4bd1a5543bf859547e3d"
assert_line "$log" "recorded_od_observations 56"
assert_line "$log" "recorded_od_stations SISL_7838,TKBL_7306,CHAL_7237"
assert_line "$log" "recorded_od_station_SISL code SISL id 7838 observations 4"
assert_line "$log" "recorded_od_station_TKBL code TKBL id 7306 observations 27"
assert_line "$log" "recorded_od_station_CHAL code CHAL id 7237 observations 25"
assert_line "$log" "recorded_od_observable one_way_range_km"
assert_line "$log" "recorded_od_obs_within_sigma_box 1"
assert_line "$log" "recorded_od_station_coords_exact 1"
assert_line "$log" "recorded_od_station_source_decimal_strings 1"
assert_line "$log" "recorded_od_station_containment_negative 1"
assert_line "$log" "recorded_od_krawczyk_inclusion 1"
assert_line "$log" "recorded_od_result ok"
grep -Eq '^recorded_od_observations_digest [0-9a-f]{64}$' "$log" || fail "missing/bad observation digest"
grep -Eq '^recorded_od_fit_max_abs_km 0\.00[0-9]+$' "$log" || fail "fit residual not inside sigma"
grep -Eq '^recorded_od_krawczyk_contraction 0\.[0-9]+$' "$log" || fail "contraction not < 1"
# Fail-closed negative: missing file and tampered one-byte file must exit nonzero.
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
if "$ROOT/build/recorded_od" "$TMP/missing.np2" > "$TMP/missing.log" 2>&1; then
  fail "recorded_od accepted missing observation file"
fi
cp "$ROOT/data/observations/gracefo1_20260513.np2" "$TMP/tampered.np2"
printf 'x' >> "$TMP/tampered.np2"
if "$ROOT/build/recorded_od" "$TMP/tampered.np2" > "$TMP/tampered.log" 2>&1; then
  fail "recorded_od accepted tampered observation file"
fi
grep -Fq 'SHA-256 mismatch' "$TMP/tampered.log" || fail "tampered file did not report SHA-256 mismatch"
echo "PASS recorded SLR OD: 56 real normal-point ranges (SISL/TKBL/CHAL, GRACE-FO-1 2026-05-13), fit max residual $(awk '/^recorded_od_fit_max_abs_km /{print $2}' "$log") km, Krawczyk contraction $(awk '/^recorded_od_krawczyk_contraction /{print $2}' "$log"), inclusion-certified; tampered/missing file rejected"
echo "== prove_recorded_od PASS =="
