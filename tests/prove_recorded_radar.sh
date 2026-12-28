#!/usr/bin/env bash
source "$(dirname "$0")/lib.sh"
echo "== prove_recorded_radar =="
mkdir -p build artifacts/logs
rustc -O --edition 2021 tools/recorded_radar.rs -o build/recorded_radar \
  > "$ART/logs/recorded_radar_build.log" 2>&1 || fail "recorded_radar build failed"
build/recorded_radar > "$ART/logs/recorded_radar.log" 2>&1 || { tail -20 "$ART/logs/recorded_radar.log" >&2 || true; fail "recorded_radar failed"; }
log="$ART/logs/recorded_radar.log"
assert_line "$log" "recorded_radar_result ok"
assert_line "$log" "recorded_radar_observations real_recorded_eiscat_uhf_radar"
assert_line "$log" "recorded_radar_catalog_satellite PROBA-1"
assert_line "$log" "recorded_radar_norad 26958"
assert_line "$log" "recorded_radar_station EISCAT_TROMSO_UHF"
assert_line "$log" "recorded_radar_data_sha256 b8e0b55f678a3e8b10fa7f451b1de216b1864dbba82a24248df8dd9025f029ba"
assert_line "$log" "recorded_radar_observations_count 4"
assert_line "$log" "recorded_radar_observables_count 16"
assert_line "$log" "recorded_radar_obs_within_sigma_box 1"
assert_line "$log" "recorded_radar_scope recorded_eiscat_uhf_radar_range_rangerate_az_el_fit;two_body_j2;interval_krawczyk_on_recorded_central_values;residual_box_checked_separately"
assert_line "$log" "recorded_radar_interval_krawczyk_inclusion 1"
assert_line "$log" "recorded_radar_krawczyk_observable_mode recorded_central_values"
assert_line "$log" "recorded_radar_interval_scope interval_krawczyk_certified_recorded_point_observables_with_declared_sigma_box_residual_checked_separately"
assert_has "$log" "recorded_radar_fit_method deterministic_levenberg_marquardt_f64_two_body_j2"
rms="$(awk '/^recorded_radar_fit_rms_range_m /{print $2}' "$log")"
rmsv="$(awk '/^recorded_radar_fit_rms_range_rate_m_s /{print $2}' "$log")"
awk -v r="$rms" 'BEGIN{exit !(r > 0 && r < 10)}' || fail "bad range fit RMS: $rms"
awk -v r="$rmsv" 'BEGIN{exit !(r > 0 && r < 1)}' || fail "bad range-rate fit RMS: $rmsv"
contraction="$(awk '/^recorded_radar_interval_krawczyk_contraction /{print $2}' "$log")"
awk -v c="$contraction" 'BEGIN{exit !(c > 0 && c < 1)}' || fail "bad radar Krawczyk contraction: $contraction"
echo "PASS real recorded EISCAT radar OD: PROBA-1 4 epochs range+range-rate+az+el, range RMS ${rms} m, range-rate RMS ${rmsv} m/s, all observations inside declared sigma box, interval Krawczyk on recorded central values certified (contraction ${contraction})"

tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
if build/recorded_radar "$tmp/missing.csv" > "$ART/logs/recorded_radar_missing.log" 2>&1; then
  fail "missing observation file accepted"
fi
grep -q "read" "$ART/logs/recorded_radar_missing.log" || fail "missing file did not report read error"
cp data/observations/eiscat_proba1_20101201.csv "$tmp/tampered.csv"
printf ' ' >> "$tmp/tampered.csv"
if build/recorded_radar "$tmp/tampered.csv" > "$ART/logs/recorded_radar_tamper.log" 2>&1; then
  fail "tampered observation file accepted"
fi
grep -q "SHA-256 mismatch" "$ART/logs/recorded_radar_tamper.log" || fail "tamper did not report SHA-256 mismatch"
echo "PASS recorded radar fail-closed: missing and tampered observation files rejected"
echo "== prove_recorded_radar PASS =="
