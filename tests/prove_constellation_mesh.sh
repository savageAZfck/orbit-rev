#!/usr/bin/env bash
source "$(dirname "$0")/lib.sh"
echo "== prove_constellation_mesh =="
check_kernel src/constellation_mesh.cy "$ART/logs/constellation_check.log"
revcheck_kernel src/constellation_mesh.cy "$ART/logs/constellation_revcheck.log"
rev_emit_kernel src/constellation_mesh.cy constellation_mesh
run_kernel src/constellation_mesh.cy "$ART/logs/constellation_run.log"
mlog="$ART/logs/constellation_run.log"
assert_line "$mlog" "mesh_objects 1024"
assert_line "$mlog" "constellation_shards 2"
assert_line "$mlog" "shard_a_objects 512"
assert_line "$mlog" "shard_b_objects 512"
assert_line "$mlog" "shard_a_packed_lanes 256"
assert_line "$mlog" "shard_b_packed_lanes 256"
assert_line "$mlog" "objects_per_lane 2"
assert_line "$mlog" "boundary_seam_lanes 32"
assert_line "$mlog" "boundary_seam_objects 64"
assert_line "$mlog" "seam_state_max_delta 0"
assert_line "$mlog" "boundary_continuity true"
assert_line "$mlog" "witness_protocol mutual_sha256"
assert_line "$mlog" "screening_complexity_ops 66560"
assert_line "$mlog" "screening_central_drift_ops 1024"
assert_line "$mlog" "screening_neighbor_ops 65536"
assert_line "$mlog" "screening_neighbor_bound 64"
assert_line "$mlog" "naive_all_pairs_ops 1047552"
assert_line "$mlog" "screening_subquadratic 1"
assert_line "$mlog" "screening_reduction_x 15"
assert_line "$mlog" "multipole_model conservative_cell_opening_stencil"
assert_line "$mlog" "multipole_order 2"
assert_line "$mlog" "multipole_depth 3"
assert_line "$mlog" "multipole_cells 32"
assert_line "$mlog" "multipole_packed_lanes 256"
assert_line "$mlog" "multipole_transfer_ops 192"
assert_line "$mlog" "mesh_ops_per_tick 320"
assert_line "$mlog" "multipole_sum_conserved_by_construction 1"
assert_line "$mlog" "multipole_total_momentum_delta 0"
assert_line "$mlog" "stored_snapshots 0"
assert_line "$mlog" "rewind_max_delta 0"
assert_line "$mlog" "recovered 1"
assert_line "$mlog" "uncall_rewind 1"
[ "$(grep -c '^state_a ' "$mlog")" = "256" ] || fail "shard_a packed state count != 256"
[ "$(grep -c '^state_b ' "$mlog")" = "256" ] || fail "shard_b packed state count != 256"
echo "PASS constellation mesh 1,024-object LEO constellation shards=2 seam_objects=64 seam_delta=0 rewind max|Δ|=0"
[ -x "$ROOT/build/orbit_witness" ] || rustc -O "$ROOT/tools/orbit_witness.rs" -o "$ROOT/build/orbit_witness"
"$ROOT/build/orbit_witness" "$mlog" > "$ART/logs/constellation_witness.log" 2>&1 || fail "orbit_witness failed"
wlog="$ART/logs/constellation_witness.log"
assert_line "$wlog" "witness_objects 1024"
assert_line "$wlog" "seam_pairs 64"
assert_line "$wlog" "seam_continuity_max_delta 0"
assert_line "$wlog" "mutual_witness 1"
assert_line "$wlog" "mutual_witness_verified 1"
assert_line "$wlog" "single_bit_tamper_detected 1"
assert_line "$wlog" "result ok"
for key in witness_a_sha256 witness_b_sha256 mutual_transcript_sha256 mutual_attest_a_sha256 mutual_attest_b_sha256; do
  grep -Eq "^${key} [0-9a-f]{64}$" "$wlog" || fail "missing/bad $key in orbit witness log"
done
echo "PASS constellation mutual cryptographic witnessing: SHA-256 shard witnesses, seam pairs=64, single-bit tamper detected"

# ANE parity both shards
for shard in a b; do
  name="constellation_${shard}"
  data="examples/constellation_mesh_shard_${shard}_data.txt"
  vm="examples/constellation_mesh_shard_${shard}_step_vm.cy"
  clog="$ART/ane/${name}.log"
  ok=0
  for attempt in 1 2 3; do
    rm -rf "$ART/ane/${name}_dir"
    set +e
    "$AT" run "$data" "$ART/ane/${name}_dir" 1 0 > "$clog" 2>&1
    rc=$?
    set -e
    if [ "$rc" -eq 0 ]; then ok=1; break; fi
  done
  [ "$ok" -eq 1 ] || { tail -30 "$clog" >&2 || true; fail "ANE run failed for $name"; }
  assert_line "$clog" "ane_execution e5rt"
  assert_line "$clog" "external_model_runtime 0"
  assert_line "$clog" "result ok"
  assert_line "$clog" "latency_pass 1"
  lat="$(awk '/^latency_us /{print $2}' "$clog")"
  [ -n "$lat" ] || fail "missing latency_us for $name"
  "$COYOTE" run "$vm" --cpu > "$ART/logs/${name}_vm_full.log" 2>&1 || fail "VM wrapper failed for $name"
  grep '^out ' "$clog" > "$ART/logs/${name}_ane.out" || true
  grep '^out ' "$ART/logs/${name}_vm_full.log" > "$ART/logs/${name}_vm.out" || true
  [ -s "$ART/logs/${name}_ane.out" ] || fail "no ANE out lines for $name"
  diff -u "$ART/logs/${name}_vm.out" "$ART/logs/${name}_ane.out" > "$ART/logs/${name}_ane_parity.diff" || fail "ANE/VM parity mismatch for $name"
  echo "PASS ANE parity $name fields=$(wc -l < "$ART/logs/${name}_ane.out" | tr -d ' ') latency_us=$lat"
done
verilog_kernel src/constellation_mesh.cy shard_a_step examples/constellation_mesh_shard_a_step.vec examples/constellation_mesh_shard_a_step_vm.cy constellation_mesh_a
verilog_kernel src/constellation_mesh.cy shard_b_step examples/constellation_mesh_shard_b_step.vec examples/constellation_mesh_shard_b_step_vm.cy constellation_mesh_b
echo "== prove_constellation_mesh PASS =="
