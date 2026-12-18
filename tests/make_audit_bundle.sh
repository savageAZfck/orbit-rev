#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
OUT="artifacts/audit"
rm -rf "$OUT"
mkdir -p "$OUT/verilog" "$OUT/certs" "$OUT/logs" "$OUT/src" "$OUT/vectors" "$OUT/expected" "$OUT/tools" "$OUT/data"
cp src/*.cy "$OUT/src/"
cp tools/hifi_orbit.rs tools/fmm_catalog.rs tools/crash_model.rs "$OUT/tools/"
cp -R data/egm data/tle data/cdm data/debris_catalog "$OUT/data/"
cp examples/*.vec "$OUT/vectors/"
cp artifacts/verilog/*.net.json artifacts/verilog/*.adi.json artifacts/verilog/*.v "$OUT/verilog/"
cp artifacts/certs/*.json "$OUT/certs/"
cp artifacts/logs/*.log artifacts/logs/*.out "$OUT/logs/"
for tag in orbit_symplectic debris_rewind orbit_revtrain enc_conjunction constellation_mesh_a constellation_mesh_b; do
  cp "artifacts/logs/${tag}_sim_only.out" "$OUT/expected/${tag}.out"
done
cat > "$OUT/README_AUDIT.txt" <<'EOF'
ORBIT-REV standalone audit bundle
================================
This directory contains deterministic verification artifacts:
  src/      generated coyote-apple kernel sources (.cy)
  vectors/  single-tick Verilog input vectors (.vec)
  verilog/  structural netlists (*.net.json), adiabatic cost (*.adi.json) and
            emitted structural Verilog (*.v, exactly one assign per gate)
  certs/    Landauer energy certificates (garbage_bits_max 0)
  logs/     proof, ANE parity and operational-engine receipts
  expected/ expected Verilog simulator output for each netlist/vector pair
  tools/    operational Rust engines: hifi_orbit, fmm_catalog, crash_model
  data/     EGM96 coefficients, real CelesTrak TLEs/SGP4 reference, NASA CARA
            CDM extract, and real debris-cloud TLE catalog with provenance

External verification requires only Rust (to build tools/verilog_export) and
standard Unix tools. It does NOT require coyote-apple, mil_infer or an ANE.
Run from the repository root:
  make verify_audit
This checks SHA256SUMS.txt, rebuilds the pure-Rust structural Verilog
simulator/certifier, re-simulates every netlist/vector pair, re-verifies every
Landauer certificate, and diffs simulator output against expected/.
EOF
(
  cd "$OUT"
  find . -type f ! -name SHA256SUMS.txt | sort | xargs shasum -a 256 > SHA256SUMS.txt
)
echo "audit bundle written to $OUT ($(find "$OUT" -type f | wc -l | tr -d ' ') files)"
