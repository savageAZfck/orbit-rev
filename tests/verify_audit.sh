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
TMP="artifacts/verify_audit"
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
echo "PASS verify_audit: manifest, 6 structural netlists, Landauer certs and Verilog-vs-expected simulation all verified offline"
echo "== verify_audit PASS =="
