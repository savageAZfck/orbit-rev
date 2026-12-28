#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
OUT="artifacts/audit"
rm -rf "$OUT"
mkdir -p "$OUT/verilog" "$OUT/certs" "$OUT/logs" "$OUT/src" "$OUT/vectors" "$OUT/expected" "$OUT/tools" "$OUT/data"
cp src/*.cy "$OUT/src/"
cp tools/hifi_orbit.rs tools/fmm_catalog.rs tools/crash_model.rs \
  tools/certified_fe.rs tools/certified_od.rs tools/certified_fmm.rs \
  tools/kessler_equilibrium.rs tools/certified_avoidance.rs \
  tools/malicious_screen.rs tools/catalog_shards.rs tools/sha256.rs tools/interval.rs \
  tools/exact_dyadic.rs tools/recorded_od.rs tools/recorded_radar.rs tools/recorded_slr_full.rs "$OUT/tools/"
if [ -f tools/certified_pc_screen.rs ]; then cp tools/certified_pc_screen.rs "$OUT/tools/"; fi
cp -R tools/orekit_validate "$OUT/tools/"
cp -R data/egm data/tle data/cdm data/sw data/catalog data/debris_catalog data/orekit data/observations "$OUT/data/"
cp README.md NASA_EVALUATION.md "$OUT/" 2>/dev/null || true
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
  tools/    operational Rust engines: hifi_orbit, fmm_catalog, crash_model,
            certified_fe, certified_od, certified_fmm, kessler_equilibrium,
            certified_avoidance, malicious_screen, catalog_shards, sha256,
            recorded_od, recorded_radar, recorded_slr_full; shared outward-rounded interval arithmetic (interval.rs) and
            120-bit exact dyadic interval backend (exact_dyadic.rs);
            catalog-wide interval Pc screen (certified_pc_screen.rs);
            Orekit validation harness (tools/orekit_validate)
  data/     EGM96 36x36 coefficients, NRLMSISE-00 pure-Rust source + NOAA
            space weather, real CelesTrak 14,577-object catalog snapshots,
            SGP4 reference states, CCSDS NASA CARA CDM, MASTER-8 72-shell
            profile, SATCAT RCS subset, GCAT payload dimensions, NASA SEM Mie
            table, pinned EUROLAS/EDC SLR normal points, EISCAT recorded radar
            observations and Orekit 12.1.2 reference states

External verification requires only Rust (to build tools/verilog_export) and
standard Unix tools. It does NOT require coyote-apple, mil_infer or an ANE.
Run from the repository root:
  make verify_audit
This checks SHA256SUMS.txt, rebuilds the pure-Rust structural Verilog
simulator/certifier, re-simulates every netlist/vector pair, re-verifies every
Landauer certificate, diffs simulator output against expected/, re-runs the
bundled pure-Rust proof tools, and checks the bundled multiparty_screen
kernel receipts (operators/labels/miss^2, enc_rev faithful and zero
wrong-key collisions, revcheck and rewind max|delta| 0).
EOF
(
  cd "$OUT"
  find . -type f ! -name SHA256SUMS.txt | sort | xargs shasum -a 256 > SHA256SUMS.txt
)
echo "audit bundle written to $OUT ($(find "$OUT" -type f | wc -l | tr -d ' ') files)"
