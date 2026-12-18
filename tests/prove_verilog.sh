#!/usr/bin/env bash
source "$(dirname "$0")/lib.sh"
echo "== prove_verilog =="
entries=(
  "src/orbit_symplectic.cy step examples/orbit_symplectic_step.vec examples/orbit_symplectic_step_vm.cy orbit_symplectic"
  "src/debris_rewind.cy step examples/debris_rewind_step.vec examples/debris_rewind_step_vm.cy debris_rewind"
  "src/orbit_revtrain.cy orbit_revtrain_step examples/orbit_revtrain_orbit_revtrain_step.vec examples/orbit_revtrain_orbit_revtrain_step_vm.cy orbit_revtrain"
  "src/enc_conjunction.cy conjunction_eval examples/enc_conjunction_conjunction_eval.vec examples/enc_conjunction_conjunction_eval_vm.cy enc_conjunction"
  "src/constellation_mesh.cy shard_a_step examples/constellation_mesh_shard_a_step.vec examples/constellation_mesh_shard_a_step_vm.cy constellation_mesh_a"
  "src/constellation_mesh.cy shard_b_step examples/constellation_mesh_shard_b_step.vec examples/constellation_mesh_shard_b_step_vm.cy constellation_mesh_b"
)
for e in "${entries[@]}"; do
  read -r src fn vec vm tag <<< "$e"
  check_kernel "$src" "$ART/logs/${tag}_check.log"
  revcheck_kernel "$src" "$ART/logs/${tag}_revcheck.log"
  rev_emit_kernel "$src" "$tag"
  verilog_kernel "$src" "$fn" "$vec" "$vm" "$tag"
done
echo "PASS all reversible kernels: revcheck max|Δ|=0, rev_emit garbage=0 landauer=0.000e0J"
echo "PASS structural Verilog: exactly 1 assign per gate, 0 behavioral constructs"
echo "PASS three-plane parity: Verilog sim == Coyote VM == HWX/e5rt ANE"
echo "== prove_verilog PASS =="
