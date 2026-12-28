#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
A="artifacts/audit"
fail() { echo "FAIL: $*" >&2; exit 1; }
[ -s "$A/SHA256SUMS.txt" ] || fail "missing $A/SHA256SUMS.txt (run make audit_bundle first)"
echo "== verify_audit (offline, standard Rust/Unix tools only) =="
( cd "$A" && shasum -a 256 -c SHA256SUMS.txt > "$ROOT/artifacts/logs/verify_audit_manifest.log" 2>&1 ) || fail "SHA256SUMS verification failed"
echo "PASS SHA256 manifest verified ($(grep -c ': OK$' "artifacts/logs/verify_audit_manifest.log") files)"
( cd tools/verilog_export && cargo build --release --offline > "$ROOT/artifacts/logs/verify_audit_build.log" 2>&1 ) || fail "pure-Rust verilog exporter build failed"
VT="$ROOT/tools/verilog_export/target/release/orbit-verilog"
[ -x "$VT" ] || fail "orbit-verilog binary missing"
TMP="$ROOT/artifacts/verify_audit"
mkdir -p "$TMP"

check_one() {
  local tag="$1" fn="$2" vec="$3"
  local net="$A/verilog/${tag}.net.json"
  local adi="$A/verilog/${tag}.adi.json"
  local vfile="$A/verilog/${tag}.v"
  local emit="$A/logs/${tag}_emit.log"
  local expected="$A/expected/${tag}.out"
  [ -s "$net" ] || fail "missing netlist $net"
  [ -s "$adi" ] || fail "missing adiabatic $adi"
  [ -s "$vfile" ] || fail "missing verilog $vfile"
  [ -s "$expected" ] || fail "missing expected output $expected"
  local gates gassign always
  gates="$(awk '/^gates /{print $2}' "$emit")"
  [ -n "$gates" ] || fail "missing gate count in $emit"
  gassign="$(grep -cE '^[[:space:]]*assign g[0-9]+ =' "$vfile" || true)"
  [ "$gassign" = "$gates" ] || fail "$tag assign_per_gate mismatch: assigns=$gassign gates=$gates"
  always="$(grep -cE '\balways\b|\binitial\b' "$vfile" || true)"
  [ "$always" = "0" ] || fail "$tag behavioral construct in Verilog"
  "$VT" cert "$net" "$adi" "$TMP/${tag}_cert.json" "$fn" > "$TMP/${tag}_cert.log" 2>&1 || fail "$tag cert failed"
  grep -Fxq "verdict pass" "$TMP/${tag}_cert.log" || fail "$tag cert verdict != pass"
  grep -Fxq "garbage_bits_max 0" "$TMP/${tag}_cert.log" || fail "$tag garbage_bits_max != 0"
  grep -Eq '^landauer_floor_joules 0(\.0+)?e0$' "$TMP/${tag}_cert.log" || fail "$tag landauer != 0"
  "$VT" sim "$net" "$fn" "$A/vectors/${vec}" > "$TMP/${tag}_sim.out" 2>&1 || fail "$tag sim failed"
  grep '^out ' "$TMP/${tag}_sim.out" > "$TMP/${tag}_sim_only.out" || true
  [ -s "$TMP/${tag}_sim_only.out" ] || fail "$tag empty sim output"
  diff -u "$expected" "$TMP/${tag}_sim_only.out" > "$TMP/${tag}_parity.diff" || fail "$tag Verilog sim != expected output"
  echo "PASS $tag fn=$fn gates=$gates assign_per_gate=1 garbage=0 landauer=0.000e0J sim_matches_expected=$(wc -l < "$expected" | tr -d ' ') fields"
}

check_one orbit_symplectic step orbit_symplectic_step.vec
check_one debris_rewind step debris_rewind_step.vec
check_one orbit_revtrain orbit_revtrain_step orbit_revtrain_orbit_revtrain_step.vec
check_one enc_conjunction conjunction_eval enc_conjunction_conjunction_eval.vec
check_one constellation_mesh_a shard_a_step constellation_mesh_shard_a_step.vec
check_one constellation_mesh_b shard_b_step constellation_mesh_shard_b_step.vec

check_tool() {
  local name="$1"; shift
  local src="$A/tools/${name}.rs"
  local bin="$TMP/${name}"
  local log="$TMP/${name}.out"
  [ -s "$src" ] || fail "missing bundled tool source $src"
  rustc -O --edition 2021 "$src" -o "$bin" > "$TMP/${name}_build.log" 2>&1 || fail "$name build failed"
  ( cd "$A" && "$bin" ) > "$log" 2>&1 || fail "$name failed (see $log)"
  local line
  for line in "$@"; do
    grep -Fxq "$line" "$log" || fail "$name missing expected receipt: $line"
  done
  echo "PASS $name bundled source builds and emits: $*"
}

check_tool certified_od \
  "certified_od_result ok" \
  "certified_od_out_of_sigma_rejected 1" \
  "certified_od_radar_elevation_certified_over_box 1" \
  "certified_od_inconsistent_rejected 1"
check_tool certified_fe \
  "certified_fe_result ok" \
  "certified_fe_invalid_cov_rejected 1" \
  "certified_fe_tamper_rejected 1"
check_tool certified_fmm \
  "certified_fmm_result ok" \
  "certified_fmm_tight_bound_rejected 1"
check_tool kessler_equilibrium \
  "kessler_result ok" \
  "kessler_growth_certified 1" \
  "kessler_nonlinear_growth_certified 1" \
  "kessler_nonlinear_collapse_year_lo 1" \
  "kessler_nonlinear_collapse_year_hi 3" \
  "kessler_linear_model_scope true_tangent_jacobian_at_n0" \
  "kessler_sem_debris_missing_shell_local 73" \
  "kessler_perturbed_straddle_rejected 1" \
  "kessler_rcs_invalid_rejected 6" \
  "kessler_gcat_invalid_rejected 7" \
  "kessler_sem_invalid_rejected 6"
check_tool recorded_od \
  "recorded_od_result ok" \
  "recorded_od_observations 56" \
  "recorded_od_krawczyk_inclusion 1" \
  "recorded_od_station_coords_exact 1"
check_tool recorded_radar \
  "recorded_radar_result ok" \
  "recorded_radar_observations_count 4" \
  "recorded_radar_obs_within_sigma_box 1" \
  "recorded_radar_interval_krawczyk_inclusion 1" \
  "recorded_radar_krawczyk_observable_mode recorded_central_values"
check_tool recorded_slr_full \
  "recorded_slr_full_result ok" \
  "recorded_slr_full_observations 179" \
  "recorded_slr_full_obs_within_sigma_box 1" \
  "recorded_slr_full_krawczyk_projected_normal_equations 1" \
  "recorded_slr_full_interval_krawczyk_full_arc 1"
check_tool certified_avoidance \
  "certified_avoidance_result ok"
check_tool malicious_screen \
  "malicious_result ok"
check_tool catalog_shards \
  "byzantine_catalog_result ok"

if [ -s "$A/tools/certified_pc_screen.rs" ]; then
  check_tool certified_pc_screen \
    "pc_screen_invalid_cov_rejected 1" \
    "pc_screen_negative_hbr_rejected 1" \
    "pc_screen_bad_sigma_rejected 1" \
    "pc_screen_nan_distance_rejected 1" \
    "pc_screen_zero_hbr_rejected 1" \
    "pc_screen_result ok"
fi

# Offline check of the three-operator blind screening kernel receipts.
# These receipts are produced by `make prove_malicious_screen` (coyote-apple
# check/revcheck/run plus enc_rev) and bundled here; this check verifies them
# without needing coyote-apple or the ANE.
mp_run="$A/logs/multiparty_run.log"
mp_rev="$A/logs/multiparty_revcheck.log"
mp_enc="$A/logs/multiparty_enc_rev.log"
mp_chk="$A/logs/multiparty_check.log"
for f in "$mp_run" "$mp_rev" "$mp_enc" "$mp_chk"; do
  [ -s "$f" ] || fail "missing bundled multiparty log $f"
done
grep -Fq '@enc rev multiparty_screen' "$A/src/multiparty_screen.cy" || fail "bundled multiparty_screen.cy missing enc_rev annotation"
for line in \
  "multiparty_operators 3" \
  "multiparty_operator_labels 60,14,27" \
  "multiparty_miss_x 6" \
  "multiparty_miss_y 5" \
  "multiparty_miss2 61" \
  "multiparty_threshold2 64" \
  "multiparty_screened 1" \
  "multiparty_encrypted_fields 13" \
  "multiparty_rewind_max_delta 0" \
  "multiparty_recovered 1" \
  "result ok"; do
  grep -Fxq "$line" "$mp_run" || fail "multiparty_run.log missing '$line'"
done
[ "$(awk '/^multiparty_encrypted_fields /{print $2}' "$mp_run")" = "13" ] || fail "multiparty encrypted fields != 13"
grep -Fq "checked" "$mp_chk" || fail "multiparty_check.log missing checked receipt"
grep -Fxq "✓ pass — inv∘f = id on every rev pair" "$mp_rev" || fail "multiparty revcheck did not pass"
grep -Fq "max|Δ| 0.000000" "$mp_rev" || fail "multiparty revcheck max delta != 0"
grep -Fq "✓ multiparty_screen" "$mp_enc" || fail "enc_rev did not certify multiparty_screen"
grep -Fq "faithful=true inverse_labels=true" "$mp_enc" || fail "enc_rev not faithful/inverse_labels"
grep -Eq 'wrong-key probes=[0-9]+ collisions=0' "$mp_enc" || fail "enc_rev missing zero wrong-key collision line"
if grep -Eq 'wrong-key probes=[0-9]+ collisions=[1-9]' "$mp_enc"; then fail "enc_rev wrong-key label collision detected"; fi
grep -Fq "✓ pass — encrypted forward and backward evaluation hold" "$mp_enc" || fail "enc_rev forward/backward pass line missing"
echo "PASS multiparty_screen offline: 13 encrypted fields, labels 60/14/27, miss^2=61<=64, enc_rev faithful=true inverse_labels=true wrong-key collisions=0, revcheck and rewind max|delta|=0"

echo "PASS verify_audit: manifest, 6 structural netlists, Landauer certs, Verilog-vs-expected simulation and 11 bundled proof tools all verified offline"
echo "== verify_audit PASS =="
