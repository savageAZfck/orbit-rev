#!/usr/bin/env bash
source "$(dirname "$0")/lib.sh"
echo "== prove_recorded_slr_full =="
mkdir -p build artifacts/logs
rustc -O --edition 2021 tools/recorded_slr_full.rs -o build/recorded_slr_full \
  > "$ART/logs/recorded_slr_full_build.log" 2>&1 || fail "recorded_slr_full build failed"
build/recorded_slr_full > "$ART/logs/recorded_slr_full.log" 2>&1 || fail "recorded_slr_full failed"
log="$ART/logs/recorded_slr_full.log"
assert_line "$log" "recorded_slr_full_catalog_satellite LAGEOS-1"
assert_line "$log" "recorded_slr_full_norad 8820"
assert_line "$log" "recorded_slr_full_observations 179"
assert_line "$log" "recorded_slr_full_station_count 8"
assert_line "$log" "recorded_slr_full_pass_segments 30"
assert_line "$log" "recorded_slr_full_multi_orbit 1"
assert_line "$log" "recorded_slr_full_obs_within_sigma_box 1"
assert_line "$log" "recorded_slr_full_multiple_shooting_segments 236"
assert_line "$log" "recorded_slr_full_multiple_shooting_unknowns 1416"
assert_line "$log" "recorded_slr_full_multiple_shooting_equations 1416"
assert_line "$log" "recorded_slr_full_multiple_shooting_max_segment_s 1800.0"
assert_line "$log" "recorded_slr_full_krawczyk_projected_normal_equations 1"
assert_line "$log" "recorded_slr_full_interval_krawczyk_full_arc 1"
assert_line "$log" "recorded_slr_full_scope real_recorded_slr_ranges_not_radar;multi_orbit_38h_multi_station_range_only;force_two_body_j2_sun_moon_srp_not_full_egm96_no_drag;full_arc_multiple_shooting_projected_normal_equation_interval_krawczyk_certified"
assert_line "$log" "recorded_slr_full_result ok"
rms="$(awk '/^recorded_slr_full_fit_rms_km /{print $2}' "$log")"
max="$(awk '/^recorded_slr_full_fit_max_abs_km /{print $2}' "$log")"
awk -v r="$rms" 'BEGIN{exit !(r > 0 && r < 0.15)}' || fail "bad fit RMS: $rms"
awk -v m="$max" 'BEGIN{exit !(m > 0 && m < 0.15)}' || fail "bad fit max: $max"
contraction="$(awk '/^recorded_slr_full_interval_krawczyk_contraction /{print $2}' "$log")"
awk -v c="$contraction" 'BEGIN{exit !(c > 0 && c < 1)}' || fail "bad SLR projected Krawczyk contraction: $contraction"
center="$(awk '/^recorded_slr_full_krawczyk_center_max_scaled /{print $2}' "$log")"
kmax="$(awk '/^recorded_slr_full_krawczyk_max_abs_scaled /{print $2}' "$log")"
awk -v c="$center" -v k="$kmax" 'BEGIN{exit !(c > 0 && k > c && k < 1)}' || fail "bad SLR projected Krawczyk box scaling: center=$center max=$kmax"
echo "PASS multi-orbit recorded SLR fit: 179 real LAGEOS-1 normal points, 8 stations, 30 pass segments, 38.218 h, RMS ${rms} km, max ${max} km, 236 shooting segments / 1416 unknowns projected-normal-equation Krawczyk full-arc certified (contraction ${contraction})"

tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cp data/observations/lageos1_20261225.np2 data/observations/lageos1_20261226.np2 "$tmp/"
# Tampered data must fail closed.
printf ' ' >> "$tmp/lageos1_20261226.np2"
if build/recorded_slr_full "$tmp" > "$ART/logs/recorded_slr_full_tamper.log" 2>&1; then
  fail "tampered observation file accepted"
fi
grep -q "SHA-256 mismatch" "$ART/logs/recorded_slr_full_tamper.log" || fail "tamper did not report SHA-256 mismatch"
# Missing data must fail closed.
rm -f "$tmp/lageos1_20261226.np2"
if build/recorded_slr_full "$tmp" > "$ART/logs/recorded_slr_full_missing.log" 2>&1; then
  fail "missing observation file accepted"
fi
grep -q "read" "$ART/logs/recorded_slr_full_missing.log" || fail "missing file did not report read error"
echo "PASS recorded SLR full fail-closed: tampered and missing files rejected"
echo "== prove_recorded_slr_full PASS =="
