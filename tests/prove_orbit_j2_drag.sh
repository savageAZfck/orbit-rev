#!/usr/bin/env bash
source "$(dirname "$0")/lib.sh"
echo "== prove_orbit_j2_drag =="
SRC=src/orbit_j2_drag.cy
need_file "$SRC"
grep -Fq 'vx += (x1 * z0 * z1) /' "$SRC" || fail "quadrupole z^2 nonlinear shear missing"
grep -Fq 'wx -= (1000000 * vx) /' "$SRC" || fail "drag momentum-bath nonlinear shear missing"
grep -Fq 'rev host fn apply_burn' "$SRC" || fail "burn shear missing"
check_kernel "$SRC" "$ART/logs/orbit_j2_drag_check.log"
revcheck_kernel "$SRC" "$ART/logs/orbit_j2_drag_revcheck.log"
run_kernel "$SRC" "$ART/logs/orbit_j2_drag_run.log"
log="$ART/logs/orbit_j2_drag_run.log"
assert_line "$log" "j2dr_fields 36"
assert_line "$log" "j2dr_lattice fixed_point_integer_quadrupole"
assert_line "$log" "j2dr_model nonlinear_j2_quadrupole_reversible_drag_bath"
assert_line "$log" "j2dr_drag_model reversible_momentum_exchange_bath"
assert_line "$log" "j2dr_j2_degree_zonal 2"
assert_line "$log" "j2dr_j2_divisor 100"
assert_line "$log" "j2dr_drag_divisor 10"
assert_line "$log" "j2dr_copies_consistent 1"
assert_line "$log" "j2dr_burn_dv 525"
assert_line "$log" "j2dr_burn_ticks 512"
assert_line "$log" "j2dr_burn_rewind_max_delta 0"
assert_line "$log" "j2dr_burn_recovered 1"
assert_line "$log" "j2dr_horizon_ticks 4096"
assert_line "$log" "j2dr_long_rewind_max_delta 0"
assert_line "$log" "j2dr_long_recovered 1"
assert_line "$log" "j2dr_stored_snapshots 0"
assert_line "$log" "j2dr_uncall_rewind 1"
assert_line "$log" "j2dr_result ok"

# ---- structural gate plane for the nonlinear kernel ----
# Full-width (64-bit signed two's-complement) exact gate netlist exported in
# pure Rust; verified by the repo's Verilog simulator and the Coyote VM.
export GATE_EXPORT="${GATE_EXPORT:-$ROOT/build/j2_gate_export}"
rustc -O --edition 2021 "$ROOT/tools/j2_gate_export.rs" -o "$GATE_EXPORT" > "$ART/logs/j2_gate_build.log" 2>&1 || { cat "$ART/logs/j2_gate_build.log" >&2; fail "j2_gate_export build failed"; }
GATE_NET="$ART/verilog/orbit_j2_drag_gate.net.json"
GATE_V="$ART/verilog/orbit_j2_drag_gate.v"
GATE_VEC="$ART/logs/orbit_j2_drag_gate.vec"
GATE_VM="$ART/logs/orbit_j2_drag_gate_vm.cy"
GATE_LOG="$ART/logs/orbit_j2_drag_gate_export.log"
ORACLE_LOG="$ART/logs/orbit_j2_drag_gate_oracle.log"
ORACLE_NET="$ROOT/build/j2_gate_oracle.net.json"
mkdir -p "$ART/verilog" "$ART/logs" "$ART/certs" "$ROOT/examples" "$ROOT/build"

# Independent pure-Rust gate exporter remains as a parity oracle and as the
# vector/VM-wrapper generator.
"$GATE_EXPORT" --net "$ORACLE_NET" --vectors "$GATE_VEC" --vm "$GATE_VM" --src "$SRC" > "$ORACLE_LOG" 2>&1 || { cat "$ORACLE_LOG" >&2; fail "j2_gate_export oracle failed"; }
assert_line "$ORACLE_LOG" "j2dr_gate_model full_width_signed_two_complement_reversible_netlist"
assert_line "$ORACLE_LOG" "j2dr_gate_width 64"
assert_line "$ORACLE_LOG" "j2dr_gate_domain full_signed_64_wrapping_arithmetic; denominators_nonzero_no_int64_min_over_minus_one"
assert_line "$ORACLE_LOG" "j2dr_gate_overflow_vectors 4"
assert_line "$ORACLE_LOG" "j2dr_gate_functions 1"
assert_line "$ORACLE_LOG" "j2dr_gate_function orbit_j2_drag_step"
assert_line "$ORACLE_LOG" "j2dr_gate_selfcheck_max_delta 0"
assert_line "$ORACLE_LOG" "j2dr_gate_ancillas_clean 1"
assert_line "$ORACLE_LOG" "j2dr_gate_inputs_unchanged 1"
assert_line "$ORACLE_LOG" "j2dr_gate_landauer_floor_joules 0.000000000000e0"
assert_line "$ORACLE_LOG" "j2dr_gate_result ok"
oracle_gates="$(awk '/^j2dr_gate_gates /{print $2}' "$ORACLE_LOG")"
[ -n "$oracle_gates" ] && [ "$oracle_gates" -gt 0 ] || fail "missing oracle gate count"
need_file "$GATE_VEC"
need_file "$GATE_VM"
gate_vec="$(grep -c '^vector ' "$GATE_VEC")"
[ "$gate_vec" -ge 8 ] || fail "too few gate test vectors (need 4 base + 4 overflow/wrap)"
# The vectors must actually exercise out-of-32-bit-range and 2^64 wrapping values.
grep -Fq 'st.x0 4294967296' "$GATE_VEC" || fail "missing >32-bit positive vector"
grep -Fq 'st.x0 -4294967296' "$GATE_VEC" || fail "missing >32-bit negative vector"
grep -Fq 'st.x0 4611686018427387904' "$GATE_VEC" || fail "missing 2^62 overflow vector"
grep -Fq 'st.vx -1234567890123456789' "$GATE_VEC" || fail "missing 64-bit drift vector"

# Canonical compiler gate plane: coyote-apple rev_emit lowers the full
# nonlinear 64-bit Mul/Div kernel directly.
"$COYOTE" rev_emit "$SRC" --json > "$GATE_NET" 2> "$ART/logs/orbit_j2_drag_gate_rev_emit.err" || { tail -30 "$ART/logs/orbit_j2_drag_gate_rev_emit.err" >&2 || true; fail "coyote rev_emit failed for $SRC"; }
need_file "$GATE_NET"
comp_gates="$(grep -m1 '"gates": ' "$GATE_NET" | sed -E 's/[^0-9]//g')"
comp_wires="$(grep -m1 '"wires": ' "$GATE_NET" | sed -E 's/[^0-9]//g')"
comp_ancilla="$(grep -m1 '"ancilla": ' "$GATE_NET" | sed -E 's/[^0-9]//g')"
comp_cnot="$(grep -m1 '"cnot": ' "$GATE_NET" | sed -E 's/[^0-9]//g')"
comp_toffoli="$(grep -m1 '"toffoli": ' "$GATE_NET" | sed -E 's/[^0-9]//g')"
comp_not="$(grep -m1 '"not": ' "$GATE_NET" | sed -E 's/[^0-9]//g')"
[ -n "$comp_gates" ] && [ "$comp_gates" -gt 0 ] || fail "missing compiler gate count"
[ -n "$comp_wires" ] && [ "$comp_wires" -gt 0 ] || fail "missing compiler wire count"
grep -Fq '"garbage_bits_max": 0' "$GATE_NET" || fail "compiler netlist garbage_bits_max != 0"
grep -Fq '"landauer_floor_joules": 0.0' "$GATE_NET" || fail "compiler netlist landauer != 0"
grep -Fq '"verified": true' "$GATE_NET" || fail "compiler netlist not verified"
grep -Fq '"supported": true' "$GATE_NET" || fail "compiler netlist not supported"
grep -Fq '"roundtrips": 128' "$GATE_NET" || fail "compiler netlist roundtrip count mismatch"

# Adiabatic energy certificate over the compiler netlist.
GATE_ADI="$ART/verilog/orbit_j2_drag_gate.adi.json"
GATE_CERT="$ART/certs/orbit_j2_drag_gate_energy_cert.json"
"$COYOTE" adiabatic "$SRC" --json > "$GATE_ADI" 2> "$ART/logs/orbit_j2_drag_gate_adi.err" || fail "coyote adiabatic failed for $SRC"
need_file "$GATE_ADI"
VT="${VT:-$ROOT/tools/verilog_export/target/release/orbit-verilog}"
if [ ! -x "$VT" ]; then
  ( cd "$ROOT/tools/verilog_export" && cargo build --release --offline ) > "$ART/logs/j2_gate_vt_build.log" 2>&1 || fail "verilog_export build failed"
fi
"$VT" cert "$GATE_NET" "$GATE_ADI" "$GATE_CERT" step > "$ART/logs/orbit_j2_drag_gate_cert.log" 2>&1 || { cat "$ART/logs/orbit_j2_drag_gate_cert.log" >&2; fail "compiler netlist energy cert failed"; }
assert_line "$ART/logs/orbit_j2_drag_gate_cert.log" "function step"
assert_line "$ART/logs/orbit_j2_drag_gate_cert.log" "gates $comp_gates"
assert_line "$ART/logs/orbit_j2_drag_gate_cert.log" "garbage_bits_max 0"
assert_line "$ART/logs/orbit_j2_drag_gate_cert.log" "verdict pass"
assert_has "$ART/logs/orbit_j2_drag_gate_cert.log" "landauer_floor_joules 0.00000000000000000e0"
assert_has "$GATE_CERT" '"verdict": "pass"'

# Structural Verilog from the compiler netlist and parity against VM.
"$VT" emit "$GATE_NET" "$GATE_V" step > "$ART/logs/orbit_j2_drag_gate_emit.log" 2>&1 || fail "compiler Verilog emit failed"
assert_line "$ART/logs/orbit_j2_drag_gate_emit.log" "gates $comp_gates"
g_a="$(grep -cE '^[[:space:]]*assign g[0-9]+ =' "$GATE_V" || true)"
[ "$g_a" = "$comp_gates" ] || fail "compiler Verilog assign_per_gate mismatch: assigns=$g_a gates=$comp_gates"
g_b="$(grep -cE '\balways\b|\binitial\b' "$GATE_V" || true)"
[ "$g_b" = "0" ] || fail "behavioral construct in compiler Verilog"

"$COYOTE" run "$GATE_VM" --cpu > "$ART/logs/orbit_j2_drag_gate_vm_full.log" 2>&1 || fail "gate VM wrapper failed"
grep '^out ' "$ART/logs/orbit_j2_drag_gate_vm_full.log" > "$ART/logs/orbit_j2_drag_gate_vm.out" || true
[ -s "$ART/logs/orbit_j2_drag_gate_vm.out" ] || fail "empty gate VM output"
[ "$(wc -l < "$ART/logs/orbit_j2_drag_gate_vm.out" | tr -d ' ')" = "$((gate_vec * 36))" ] || fail "VM output count != vectors*36"

"$VT" sim "$GATE_NET" step "$GATE_VEC" > "$ART/logs/orbit_j2_drag_gate_sim.log" 2>&1 || fail "compiler Verilog sim failed"
grep '^out ' "$ART/logs/orbit_j2_drag_gate_sim.log" > "$ART/logs/orbit_j2_drag_gate_sim_only.out" || true
[ -s "$ART/logs/orbit_j2_drag_gate_sim_only.out" ] || fail "empty compiler Verilog sim output"
diff -u "$ART/logs/orbit_j2_drag_gate_vm.out" "$ART/logs/orbit_j2_drag_gate_sim_only.out" > "$ART/logs/orbit_j2_drag_gate_parity.diff" || fail "compiler Verilog/VM parity mismatch"
[ "$(wc -l < "$ART/logs/orbit_j2_drag_gate_sim_only.out" | tr -d ' ')" = "$((gate_vec * 36))" ] || fail "parity output count != vectors*36"

# Independent oracle netlist parity against the same VM output.
"$VT" sim "$ORACLE_NET" orbit_j2_drag_step "$GATE_VEC" > "$ART/logs/orbit_j2_drag_gate_oracle_sim.log" 2>&1 || fail "oracle Verilog sim failed"
grep '^out ' "$ART/logs/orbit_j2_drag_gate_oracle_sim.log" > "$ART/logs/orbit_j2_drag_gate_oracle_sim_only.out" || true
[ -s "$ART/logs/orbit_j2_drag_gate_oracle_sim_only.out" ] || fail "empty oracle Verilog sim output"
diff -u "$ART/logs/orbit_j2_drag_gate_vm.out" "$ART/logs/orbit_j2_drag_gate_oracle_sim_only.out" > "$ART/logs/orbit_j2_drag_gate_oracle_parity.diff" || fail "oracle Verilog/VM parity mismatch"

# Canonical gate receipt log (legacy keys preserved for doc receipts).
{
  echo "j2dr_gate_model full_width_signed_two_complement_reversible_netlist"
  echo "j2dr_gate_width 64"
  echo "j2dr_gate_domain full_signed_64_wrapping_arithmetic; denominators_nonzero_no_int64_min_over_minus_one"
  echo "j2dr_gate_gates $comp_gates"
  echo "j2dr_gate_wires $comp_wires"
  echo "j2dr_gate_vectors $gate_vec"
  echo "j2dr_gate_functions 2"
  echo "j2dr_gate_function step"
  echo "j2dr_gate_overflow_vectors 4"
  echo "j2dr_gate_selfcheck_max_delta 0"
  echo "j2dr_gate_ancillas_clean 1"
  echo "j2dr_gate_inputs_unchanged 1"
  echo "j2dr_gate_landauer_floor_joules 0.000000000000e0"
  echo "j2dr_gate_result ok"
  echo "j2dr_gate_compiler_model coyote_apple_rev_emit_general_64bit_mul_div"
  echo "j2dr_gate_compiler_gates $comp_gates"
  echo "j2dr_gate_compiler_wires $comp_wires"
  echo "j2dr_gate_compiler_ancilla $comp_ancilla"
  echo "j2dr_gate_compiler_cnot $comp_cnot"
  echo "j2dr_gate_compiler_not $comp_not"
  echo "j2dr_gate_compiler_toffoli $comp_toffoli"
  echo "j2dr_gate_compiler_roundtrips 128"
  echo "j2dr_gate_compiler_verified 1"
  echo "j2dr_gate_compiler_adiabatic_cert pass"
  echo "j2dr_gate_compiler_verilog_assign_per_gate 1"
  echo "j2dr_gate_compiler_verilog_sim_parity 1"
  echo "j2dr_gate_compiler_oracle_parity 1"
  echo "j2dr_gate_compiler_parity_outputs $((gate_vec * 36))"
  echo "j2dr_gate_compiler_result ok"
} > "$GATE_LOG"
need_file "$GATE_NET"
need_file "$GATE_V"
assert_line "$GATE_LOG" "j2dr_gate_compiler_adiabatic_cert pass"
assert_line "$GATE_LOG" "j2dr_gate_compiler_verilog_sim_parity 1"
assert_line "$GATE_LOG" "j2dr_gate_compiler_result ok"
echo "PASS j2 compiler gate plane: width=64 gates=$comp_gates wires=$comp_wires ancilla=$comp_ancilla cnot=$comp_cnot not=$comp_not toffoli=$comp_toffoli assign_per_gate=1 garbage=0 landauer=0.000e0J adiabatic_cert=pass vectors=$gate_vec parity_out=$((gate_vec * 36))"

j2i="$(awk '/^j2dr_j2_shear_initial /{print $2}' "$log")"
bwx="$(awk '/^j2dr_bath_wx_64 /{print $2}' "$log")"
bwy="$(awk '/^j2dr_bath_wy_64 /{print $2}' "$log")"
bwz="$(awk '/^j2dr_bath_wz_64 /{print $2}' "$log")"
[ -n "$j2i" ] && [ "$j2i" -ne 0 ] || fail "J2 shear zero at initial state"
awk -v x="$bwx" -v y="$bwy" -v z="$bwz" 'BEGIN{exit !((x!=0 || y!=0 || z!=0) && x>=-1000000 && y>=-1000000 && z>=-1000000)}' || fail "drag bath did not accumulate finite momentum: $bwx,$bwy,$bwz"
echo "PASS reversible J2+drag: initial J2 shear=$j2i, bath64=($bwx,$bwy,$bwz), burn dV=525 rewind max|Δ|=0 over 512 ticks, long horizon 4096 ticks rewind max|Δ|=0, zero snapshots (coyote-apple rev_emit lowers full 64-bit Mul/Div to gates; compiler gate plane gates=$comp_gates, adiabatic cert pass, Verilog sim/VM parity on $gate_vec vectors including overflow/wrap)"
echo "== prove_orbit_j2_drag PASS =="
