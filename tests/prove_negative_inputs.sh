#!/usr/bin/env bash
# prove_negative_inputs.sh - fail-closed bad-input checks for orbit-rev proof tools.
#
# Each tool is built into a temporary directory and run from isolated temporary
# working directories with malformed, NaN, or missing input data.  Every case
# must exit nonzero (and must not print a false ok receipt).  Tools that take
# no external file input are checked for their built-in negative controls.
source "$(dirname "$0")/lib.sh"
echo "== prove_negative_inputs =="
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
mkdir -p "$TMP/bin" "$TMP/logs"
NLOG="$ART/logs/negative_inputs.log"
: > "$NLOG"

build_tool() {
  local name="$1"
  rustc -O --edition 2021 "$ROOT/tools/${name}.rs" -o "$TMP/bin/${name}" \
    > "$TMP/logs/build_${name}.log" 2>&1 || {
      cat "$TMP/logs/build_${name}.log" >&2
      fail "build failed for $name"
    }
}
for t in certified_od kessler_equilibrium certified_avoidance catalog_shards \
         hifi_orbit crash_model certified_fe certified_fmm malicious_screen recorded_od recorded_radar recorded_slr_full; do
  build_tool "$t"
done
if [ -f "$ROOT/tools/certified_pc_screen.rs" ]; then
  build_tool certified_pc_screen
fi

expect_fail() {
  local label="$1" dir="$2"
  shift 2
  local log="$TMP/logs/${label}.log"
  local rc=0
  set +e
  ( cd "$dir" && "$@" ) > "$log" 2>&1
  rc=$?
  set -e
  [ "$rc" -ne 0 ] || {
    cat "$log" >&2
    fail "negative input '$label' exited 0 (expected fail closed)"
  }
  if grep -Eq '(^|[[:space:]])[a-z0-9_]*result ok$' "$log"; then
    cat "$log" >&2
    fail "negative input '$label' printed an ok receipt"
  fi
  printf 'PASS negative %s rc=%s\n' "$label" "$rc" | tee -a "$NLOG"
}

expect_builtin_negatives() {
  local label="$1" dir="$2" bin="$3"
  shift 3
  local log="$TMP/logs/${label}.log"
  ( cd "$dir" && "$bin" ) > "$log" 2>&1 || {
    cat "$log" >&2
    fail "built-in negative controls failed to run for $label"
  }
  local line
  for line in "$@"; do
    grep -Fxq "$line" "$log" || fail "$label missing negative receipt '$line'"
  done
  printf 'PASS negative %s built-in controls: %s\n' "$label" "$*" | tee -a "$NLOG"
}

# ---------------------------------------------------------------- certified_od
OD="$TMP/bin/certified_od"
ODW="$TMP/od"
mkdir -p "$ODW/data/tle"
cp "$ROOT/data/tle/sgp4_ref.json" "$ODW/data/tle/sgp4_ref.json"
cp "$ROOT/data/orekit/orekit_ref.json" "$TMP/orekit_ok.json"
printf '{ not json\n' > "$TMP/orekit_bad_json.json"
printf '{"generator":"x","frame":"nan"}\n' > "$TMP/orekit_nan.json"
printf '{"generator":"x"}\n' > "$TMP/orekit_missing_case.json"
printf '{"generator":"x","name":"nodrag"}\n' > "$TMP/orekit_missing_iss.json"
grep -v 'epoch_unix_s' "$ROOT/data/orekit/orekit_ref.json" > "$TMP/orekit_missing_epoch.json"

expect_fail certified_od_missing_sgp4_ref "$TMP" "$OD" "$TMP/orekit_ok.json"
mkdir -p "$TMP/od_bad_sgp4/data/tle"
printf '{ bad sgp4 json\n' > "$TMP/od_bad_sgp4/data/tle/sgp4_ref.json"
expect_fail certified_od_malformed_sgp4_ref "$TMP/od_bad_sgp4" "$OD" "$TMP/orekit_ok.json"
mkdir -p "$TMP/od_nan_sgp4/data/tle"
awk 'BEGIN{done=0} !done && /-2240\.2826432088627/ {sub(/-2240\.2826432088627/,"NaN"); done=1} {print}' \
  "$ROOT/data/tle/sgp4_ref.json" > "$TMP/od_nan_sgp4/data/tle/sgp4_ref.json"
expect_fail certified_od_nan_sgp4_ref "$TMP/od_nan_sgp4" "$OD" "$TMP/orekit_ok.json"
expect_fail certified_od_missing_arg_file "$ODW" "$OD" "$TMP/does_not_exist.json"
expect_fail certified_od_orekit_malformed_json "$ODW" "$OD" "$TMP/orekit_bad_json.json"
expect_fail certified_od_orekit_nan "$ODW" "$OD" "$TMP/orekit_nan.json"
expect_fail certified_od_orekit_missing_case "$ODW" "$OD" "$TMP/orekit_missing_case.json"
expect_fail certified_od_orekit_missing_iss "$ODW" "$OD" "$TMP/orekit_missing_iss.json"
expect_fail certified_od_orekit_missing_epoch_field "$ODW" "$OD" "$TMP/orekit_missing_epoch.json"

# ------------------------------------------------------- kessler_equilibrium
KW="$TMP/kessler"
mkdir -p "$KW"
cp -R "$ROOT/data" "$KW/data"
mkdir -p "$TMP/kessler_empty"
expect_fail kessler_missing_data "$TMP/kessler_empty" "$TMP/bin/kessler_equilibrium"

cp "$KW/data/catalog/master8_2026_gt10cm_density.csv" "$TMP/master8_ok.csv"
sed '5s/.*/200,NaN/' "$TMP/master8_ok.csv" > "$KW/data/catalog/master8_2026_gt10cm_density.csv"
expect_fail kessler_master8_nan "$KW" "$TMP/bin/kessler_equilibrium"
sed '5s/.*/200/' "$TMP/master8_ok.csv" > "$KW/data/catalog/master8_2026_gt10cm_density.csv"
expect_fail kessler_master8_missing_field "$KW" "$TMP/bin/kessler_equilibrium"
cp "$TMP/master8_ok.csv" "$KW/data/catalog/master8_2026_gt10cm_density.csv"

cp "$KW/data/catalog/satcat_rcs.csv" "$TMP/satcat_rcs.ok"
awk -F, 'BEGIN{OFS=","} NR==2{$3="NaN"} {print}' "$TMP/satcat_rcs.ok" > "$KW/data/catalog/satcat_rcs.csv"
expect_fail kessler_satcat_rcs_nan "$KW" "$TMP/bin/kessler_equilibrium"
rm -f "$KW/data/catalog/satcat_rcs.csv"
expect_fail kessler_satcat_rcs_missing "$KW" "$TMP/bin/kessler_equilibrium"
cp "$TMP/satcat_rcs.ok" "$KW/data/catalog/satcat_rcs.csv"
cp "$KW/data/catalog/gcat_sizes.csv" "$TMP/gcat_sizes.ok"
awk -F, 'BEGIN{OFS=","} NR==2{$3="NaN"} {print}' "$TMP/gcat_sizes.ok" > "$KW/data/catalog/gcat_sizes.csv"
expect_fail kessler_gcat_sizes_nan "$KW" "$TMP/bin/kessler_equilibrium"
rm -f "$KW/data/catalog/gcat_sizes.csv"
expect_fail kessler_gcat_sizes_missing "$KW" "$TMP/bin/kessler_equilibrium"
cp "$TMP/gcat_sizes.ok" "$KW/data/catalog/gcat_sizes.csv"
cp "$KW/data/catalog/nasa_sem_mie.csv" "$TMP/nasa_sem.ok"
awk -F, 'BEGIN{OFS=","} /^[0-9]/ && !done {$2="NaN"; done=1} {print}' "$TMP/nasa_sem.ok" > "$KW/data/catalog/nasa_sem_mie.csv"
expect_fail kessler_nasa_sem_nan "$KW" "$TMP/bin/kessler_equilibrium"
rm -f "$KW/data/catalog/nasa_sem_mie.csv"
expect_fail kessler_nasa_sem_missing "$KW" "$TMP/bin/kessler_equilibrium"
cp "$TMP/nasa_sem.ok" "$KW/data/catalog/nasa_sem_mie.csv"

cp "$KW/data/debris_catalog/tle_fengyun-1c-debris.txt" "$TMP/fy1c.ok"
rm -f "$KW/data/debris_catalog/tle_fengyun-1c-debris.txt"
expect_fail kessler_missing_breakup_reference "$KW" "$TMP/bin/kessler_equilibrium"
cp "$TMP/fy1c.ok" "$KW/data/debris_catalog/tle_fengyun-1c-debris.txt"

# A single malformed numeric TLE field in an otherwise valid catalog must fail closed.
cp "$KW/data/catalog/celestrak_stations.tle" "$TMP/stations.tle.ok"
awk 'BEGIN{done=0} { if (!done && $0 ~ /^2 / && length($0) >= 63) { $0 = substr($0,1,8) "     bad" substr($0,17); done=1 } print }' \
  "$TMP/stations.tle.ok" > "$KW/data/catalog/celestrak_stations.tle"
expect_fail kessler_malformed_tle_numeric_field "$KW" "$TMP/bin/kessler_equilibrium"
awk 'BEGIN{done=0} { if (!done && $0 ~ /^2 / && length($0) >= 63) { $0 = substr($0,1,8) "     NaN" substr($0,17); done=1 } print }' \
  "$TMP/stations.tle.ok" > "$KW/data/catalog/celestrak_stations.tle"
expect_fail kessler_nan_tle_inclination "$KW" "$TMP/bin/kessler_equilibrium"
cp "$TMP/stations.tle.ok" "$KW/data/catalog/celestrak_stations.tle"

rm -f "$KW"/data/catalog/*.tle "$KW"/data/debris_catalog/*.txt 2>/dev/null || true
printf 'garbage TLE line without pair\n' > "$KW/data/catalog/not_a_tle.tle"
expect_fail kessler_malformed_catalog_tles "$KW" "$TMP/bin/kessler_equilibrium"

# ------------------------------------------------------- certified_avoidance
AW="$TMP/avoid"
mkdir -p "$AW"
expect_fail certified_avoidance_threshold_missing_value "$AW" "$TMP/bin/certified_avoidance" --threshold-m
expect_fail certified_avoidance_threshold_nan "$AW" "$TMP/bin/certified_avoidance" --threshold-m nan
expect_fail certified_avoidance_threshold_non_numeric "$AW" "$TMP/bin/certified_avoidance" --threshold-m abc
expect_fail certified_avoidance_threshold_zero "$AW" "$TMP/bin/certified_avoidance" --threshold-m 0
expect_fail certified_avoidance_threshold_negative "$AW" "$TMP/bin/certified_avoidance" --threshold-m -5
expect_fail certified_avoidance_unknown_arg "$AW" "$TMP/bin/certified_avoidance" --bogus
expect_fail certified_avoidance_invalid_burn_box "$AW" "$TMP/bin/certified_avoidance" --invalid-burn-box

# ------------------------------------------------------------- catalog_shards
CSW="$TMP/catalog_shards"
mkdir -p "$CSW"
expect_fail catalog_shards_missing_data "$CSW" "$TMP/bin/catalog_shards"
mkdir -p "$CSW/data/catalog" "$CSW/data/debris_catalog"
printf 'garbage line only\n' > "$CSW/data/catalog/broken.tle"
expect_fail catalog_shards_malformed_catalog "$CSW" "$TMP/bin/catalog_shards"
cp -R "$ROOT/data" "$TMP/cs_full_data"
rm -f "$TMP/cs_full_data/catalog/celestrak_weather.tle"
rm -rf "$CSW/data" && mv "$TMP/cs_full_data" "$CSW/data"
expect_fail catalog_shards_missing_catalog_file "$CSW" "$TMP/bin/catalog_shards"

# A malformed numeric field or truncated line in an otherwise valid catalog must fail closed.
CSW2="$TMP/catalog_shards_corrupt"
mkdir -p "$CSW2"
cp -R "$ROOT/data" "$CSW2/data"
cp "$CSW2/data/catalog/celestrak_stations.tle" "$TMP/cs_stations.tle.ok"
awk 'BEGIN{done=0} { if (!done && $0 ~ /^2 / && length($0) >= 63) { $0 = substr($0,1,8) "     bad" substr($0,17); done=1 } print }' \
  "$TMP/cs_stations.tle.ok" > "$CSW2/data/catalog/celestrak_stations.tle"
expect_fail catalog_shards_malformed_tle_numeric_field "$CSW2" "$TMP/bin/catalog_shards"
awk 'BEGIN{done=0} { if (!done && $0 ~ /^2 /) { $0 = substr($0,1,20); done=1 } print }' \
  "$TMP/cs_stations.tle.ok" > "$CSW2/data/catalog/celestrak_stations.tle"
expect_fail catalog_shards_truncated_tle_line "$CSW2" "$TMP/bin/catalog_shards"
cp "$TMP/cs_stations.tle.ok" "$CSW2/data/catalog/celestrak_stations.tle"

# ----------------------------------------------------------------- hifi_orbit
HW="$TMP/hifi"
mkdir -p "$HW"
expect_fail hifi_missing_egm "$HW" "$TMP/bin/hifi_orbit"
mkdir -p "$HW/data/egm"
awk 'BEGIN{done=0} /^[[:space:]]*[0-9]+[[:space:]]+[0-9]+[[:space:]]/ && !done { $3="bad"; done=1 } {print}' \
  "$ROOT/data/egm/egm96_36x36.txt" > "$HW/data/egm/egm96_36x36.txt"
expect_fail hifi_malformed_egm_coefficient "$HW" "$TMP/bin/hifi_orbit"

# --------------------------------------------------------------- crash_model
CRW="$TMP/crash"
mkdir -p "$CRW"
expect_fail crash_model_missing_data "$CRW" "$TMP/bin/crash_model"
CW="$TMP/crash_full"
mkdir -p "$CW"
cp -R "$ROOT/data" "$CW/data"
cp "$CW/data/catalog/master8_2026_gt10cm_density.csv" "$TMP/crash_master.ok"
sed '6s/.*/212.50,NaN/' "$TMP/crash_master.ok" > "$CW/data/catalog/master8_2026_gt10cm_density.csv"
expect_fail crash_model_master8_nan "$CW" "$TMP/bin/crash_model"
sed '6s/.*/212.50,inf/' "$TMP/crash_master.ok" > "$CW/data/catalog/master8_2026_gt10cm_density.csv"
expect_fail crash_model_master8_inf "$CW" "$TMP/bin/crash_model"
sed '6s/.*/212.50/' "$TMP/crash_master.ok" > "$CW/data/catalog/master8_2026_gt10cm_density.csv"
expect_fail crash_model_master8_missing_column "$CW" "$TMP/bin/crash_model"
sed '6s/.*/212.50,bad/' "$TMP/crash_master.ok" > "$CW/data/catalog/master8_2026_gt10cm_density.csv"
expect_fail crash_model_master8_non_numeric "$CW" "$TMP/bin/crash_model"
sed '6s/.*/212.50,0.0/' "$TMP/crash_master.ok" > "$CW/data/catalog/master8_2026_gt10cm_density.csv"
expect_fail crash_model_master8_zero_density "$CW" "$TMP/bin/crash_model"
sed '6s/.*/212.50,-1.0/' "$TMP/crash_master.ok" > "$CW/data/catalog/master8_2026_gt10cm_density.csv"
expect_fail crash_model_master8_negative_density "$CW" "$TMP/bin/crash_model"
printf '# empty\naltitude_km,density_per_km3\n' > "$CW/data/catalog/master8_2026_gt10cm_density.csv"
expect_fail crash_model_master8_empty_profile "$CW" "$TMP/bin/crash_model"
cp "$TMP/crash_master.ok" "$CW/data/catalog/master8_2026_gt10cm_density.csv"
cp "$CW/data/catalog/celestrak_stations.tle" "$TMP/crash_stations.tle.ok"
awk 'BEGIN{done=0} { if (!done && $0 ~ /^2 / && length($0) >= 63) { $0 = substr($0,1,8) "     bad" substr($0,17); done=1 } print }' \
  "$TMP/crash_stations.tle.ok" > "$CW/data/catalog/celestrak_stations.tle"
expect_fail crash_model_malformed_tle_numeric_field "$CW" "$TMP/bin/crash_model"
awk 'BEGIN{done=0} { if (!done && $0 ~ /^2 / && length($0) >= 63) { $0 = substr($0,1,8) "     NaN" substr($0,17); done=1 } print }' \
  "$TMP/crash_stations.tle.ok" > "$CW/data/catalog/celestrak_stations.tle"
expect_fail crash_model_nan_tle_inclination "$CW" "$TMP/bin/crash_model"
cp "$TMP/crash_stations.tle.ok" "$CW/data/catalog/celestrak_stations.tle"
CRW2="$TMP/crash_no_catalog"
mkdir -p "$CRW2/data/catalog"
cp "$TMP/crash_master.ok" "$CRW2/data/catalog/master8_2026_gt10cm_density.csv"
expect_fail crash_model_missing_catalog "$CRW2" "$TMP/bin/crash_model"

# --------------------------------------------------------------- recorded_od
RW="$TMP/recorded"
mkdir -p "$RW"
expect_fail recorded_od_missing_observation "$RW" "$TMP/bin/recorded_od" "$TMP/no-such.np2"
cp "$ROOT/data/observations/gracefo1_20260513.np2" "$TMP/tampered.np2"
printf 'x' >> "$TMP/tampered.np2"
expect_fail recorded_od_tampered_observation "$RW" "$TMP/bin/recorded_od" "$TMP/tampered.np2"

# ------------------------------------------------------------ recorded_radar
expect_fail recorded_radar_missing_observation "$RW" "$TMP/bin/recorded_radar" "$TMP/no-such-radar.csv"
cp "$ROOT/data/observations/eiscat_proba1_20101201.csv" "$TMP/radar_tampered.csv"
printf ' ' >> "$TMP/radar_tampered.csv"
expect_fail recorded_radar_tampered_observation "$RW" "$TMP/bin/recorded_radar" "$TMP/radar_tampered.csv"

# ------------------------------------------------------------ recorded_slr_full
expect_fail recorded_slr_full_missing_files "$RW" "$TMP/bin/recorded_slr_full" "$TMP/no-such-slr-dir"
mkdir -p "$TMP/slr_full"
cp "$ROOT/data/observations/lageos1_20261225.np2" "$ROOT/data/observations/lageos1_20261226.np2" "$TMP/slr_full/"
printf ' ' >> "$TMP/slr_full/lageos1_20261226.np2"
expect_fail recorded_slr_full_tampered_file "$RW" "$TMP/bin/recorded_slr_full" "$TMP/slr_full"

# ------------------------------------------- tools without external file input
expect_builtin_negatives certified_fe "$TMP" "$TMP/bin/certified_fe" \
  "certified_fe_invalid_cov_rejected 1" \
  "certified_fe_tamper_rejected 1" \
  "certified_fe_result ok"
expect_builtin_negatives certified_fmm "$TMP" "$TMP/bin/certified_fmm" \
  "certified_fmm_tight_bound_rejected 1" \
  "certified_fmm_result ok"
expect_builtin_negatives malicious_screen "$TMP" "$TMP/bin/malicious_screen" \
  "malicious_wrong_key_rejected 1" \
  "malicious_active_cheater_detected 1" \
  "malicious_equivocation_detected 1" \
  "malicious_equivocation_abort_proof_verified 1" \
  "malicious_drop_rejected 1" \
  "malicious_transcript_tamper_rejected 1" \
  "malicious_result ok"

# ------------------------------------- optional new catalog Pc screen tool
if [ -x "$TMP/bin/certified_pc_screen" ]; then
  PCW="$TMP/pc_empty"
  mkdir -p "$PCW"
  expect_fail certified_pc_screen_missing_catalog "$PCW" "$TMP/bin/certified_pc_screen"
  expect_builtin_negatives certified_pc_screen "$ROOT" "$TMP/bin/certified_pc_screen" \
    "pc_screen_invalid_cov_rejected 1" \
    "pc_screen_negative_hbr_rejected 1" \
    "pc_screen_bad_sigma_rejected 1" \
    "pc_screen_nan_distance_rejected 1" \
    "pc_screen_zero_hbr_rejected 1" \
    "pc_screen_result ok"
fi

echo "PASS negative inputs: all malformed/NaN/missing-field/bad-CLI cases fail closed" | tee -a "$NLOG"
echo "== prove_negative_inputs PASS =="
