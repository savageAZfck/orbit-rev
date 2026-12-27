# orbit-rev: NASA evaluation brief

`orbit-rev` combines a bit-exact reversible orbital-mechanics kernel suite with
pure-Rust operational astrodynamics engines. This brief lists what can be
evaluated, how each claim is checked, and where the inputs come from.

## What NASA can evaluate

1. **High-fidelity orbit propagation** — `tools/hifi_orbit.rs`
   - EGM96 fully normalized gravity to degree/order 36 (`data/egm/egm96_36x36.txt`).
   - NRLMSISE-00 thermosphere density driven by NOAA/SWPC space weather
     (pure-Rust vendored implementation in `data/sw/`).
   - Co-rotating drag, cannonball solar radiation pressure with Earth shadow,
     Sun and Moon third-body gravity, fixed-step RK4.
   - Independent cross-check against **ESA Orekit 12.1.2** with matching
     EGM96 36x36, Sun/Moon, SRP and atmosphere settings (8 real satellites,
     6 h and 24 h states in `data/orekit/orekit_ref.json`).
2. **NASA CARA conjunction probability** — CCSDS CDM KVN parser and full 2D
   Foster–Estes disk integral in `tools/hifi_orbit.rs`.
   - Reads the public NASA CARA ICON worked example
     (`data/cdm/cara_icon_2022.cdm`, Appendix N of
     NASA/SP-20205011318 Rev 2 Vol 2).
   - Parses states, RTN 6x6 covariances, miss distance, hard-body radius and
     published probability. Recomputed full Foster–Estes gives **162.214 ppm**
     against published **160.100 ppm** (1.32% difference, using the EME2000→ITRF
     IAU-1976 precession + IAU-1980 nutation + GAST frame model); the CDM-parsed
     self-consistency check gives **160.123 ppm**.
3. **Catalog-scale screening** — `tools/fmm_catalog.rs`
   - Real 3D fast multipole method (octree monopole/dipole/quadrupole to local
     expansion), validated against direct O(N²) summation.
   - Measured 50,000-object LEO benchmark: **423.389 ms** vs measured direct
     **5,593.1 ms** (13.21× speedup on this machine, 10 threads; timing varies
     by run).
   - Screens **14,577 unique real CelesTrak objects** (Starlink, OneWeb, GEO,
     MEO, weather, stations, breakup debris), 23,234 close pairs under 50 km,
     spatial hash checked against brute force on 2,000 objects.
4. **Debris flux and CRASH clock** — `tools/crash_model.rs`
   - Real CelesTrak snapshot of 14,577 unique objects with provenance
     (`data/catalog/README.md`).
   - 72 altitude shells at 25 km spacing, each fitted to the ESA MASTER-8
     >10 cm spatial-density profile (2026-02-01, vector-digitized from ESA
     Space Environment Report I10R1 Figure 2.10; provenance and axis
     calibration in `data/catalog/README.md`).
   - Altitude-resolved kinetic flux with real relative-velocity distribution:
     800±50 km reference shell flux **4.319465e-5 m⁻² yr⁻¹**, CRASH clock
     **2,315.1 years per satellite** or **0.2315 years for a 10,000-satellite
     constellation**; Monte Carlo 8×100-year check: 3,573 hits vs 3,455.57
     expected.
5. **Reversible, bit-exact kernels** — `src/*.cy`
   - Zero-garbage reversible gate netlists (`revcheck max|Δ| 0`, garbage bits 0,
     Landauer cost 0.0 J) for orbit propagation, debris rewind, encrypted
     conjunction screening, adaptive drag/J2 training and two-shard
     constellation witnessing; `src/multiparty_screen.cy` extends blind
     screening to three operators (13 encrypted fields, `enc_rev` faithful,
     zero wrong-key collisions).
   - `src/orbit_j2_drag.cy` is a nonlinear fixed-point reversible J2 quadrupole +
     drag kernel (36 fields): `check`, `revcheck` (2 pairs, `max|Δ| 0`) and CPU
     `uncall` rewind pass over 512 burn ticks and 4,096 horizon ticks with zero
     snapshots. `tools/j2_gate_export.rs` emits a full-width signed-64-bit
     reversible NOT/CNOT/Toffoli gate netlist and structural Verilog
     (`3,027,372` gates, `68,675` wires, `assign_per_gate=1`, zero garbage,
     Landauer `0.0 J`, Verilog-vs-Coyote-VM parity on 288 outputs across 8
     vectors including overflow/wrap). The affine `rev_emit` gate emitter still
     does not lower the kernel’s 64-bit mul/div, so there is no ANE plane or
     adiabatic certificate; the gate plane is exact for signed 64-bit wrapping
     inputs with nonzero computed denominators and no `INT64_MIN / -1`
     (documented boundary).
   - Verilog structural netlist and ANE/VM parity checks are in `make prove`;
     offline `make verify_audit` checks the bundle with standard Rust/Unix tools
     only.
6. **Certified interval, malicious-secure and full-catalog proofs** —
   - `tools/certified_fe.rs`: zero-float rational/dyadic certified 2D
     Foster–Estes disk integral; synthetic `[26241.281866210,
     26241.281866211] ppm`, NASA/CARA encounter-plane `[183.087533623678,
     183.087533623679] ppm`, width `< 5e-11 ppm`, scale-invariant, HBR-monotone,
     invalid/tamper rejected.
   - `tools/certified_od.rs`: outward-rounded 6D interval Krawczyk on the real
     ISS (NORAD 25544) reference state from the offline Orekit nodrag 6 h state
     (`data/orekit/orekit_ref.json`, propagated two-body backward to the pass
     epoch), with real ground-radar geometry (Eglin AN/FPS-85, Haystack, NASA
     Wallops; WGS84 stations, GMST rotation, topocentric range/range-rate and
     east/north direction cosines, 20 tracks / 80 observables, 10° elevation
     mask, minimum `13.347777°`); measurement boxes include sensor sigmas plus
     station-position (`0.01 km`), station-direction (`6.667e-5`), UT1
     (`0.002 s`) and step-doubling RK4 truncation error terms; box-scaled
     contraction `0.621928344214`, position radius `2.450008 km`, velocity
     radius `0.023645 km/s`, truth-in-box, out-of-sigma and tampered
     observations rejected. An independent 120-bit exact-dyadic AD path
     re-evaluates the RK4 state and radar observation map over the box, the
     6×6 Gram inversion, sigma-weighted left inverse C, and Krawczyk
     contraction/inclusion (`exact_contraction_upper 0.62192834421047821`,
     exact left-inverse residual `< 4.4e-27`). Scope: modeled radar geometry,
     not recorded radar tracks (recorded SLR tracks are certified separately by
     `make prove_recorded_od`); the residual two-body-vs-full-model discrepancy
     beyond the declared terms is not certified; station nominal coordinates
     are f64 converted exactly to dyadics.
   - `tools/recorded_od.rs`: certified OD on real recorded EUROLAS/EDC SLR
     normal points for GRACE-FO-1 (NORAD 43476, 2026-05-13, 56 range
     measurements from SISL/TKBL/CHAL, pinned file SHA-256
     `f346bd7e5ba2bd187feee7dcf3300f19f67a6c278a0a4bd1a5543bf859547e3d`), fit
     RMS `0.000560223 km`, declared range box `±0.0025 km` plus station/UT1
     terms, Krawczyk contraction `0.857797822632`, inclusion certified,
     missing/tampered files rejected. Scope: real recorded laser ranges, not
     radar; short 4.2-minute range-only two-body+J2 pass, not full-force or
     multi-orbit OD.
   - `tools/certified_fmm.rs`: cell-to-cell degree-2 local-expansion interval
     FMM with rigorous source remainder `M*rho^3*(4-3*rho)/(1-rho)^2/R^2` plus
     degree-3 local Taylor box remainder; all 512 moderate targets + 32 sampled
     targets of 50,000-object LEO shell vs exact interval direct sum; 127,255
     M2L interactions, max rho `0.049659`, rigorous absolute error bound
     `2.416375828e-3`, relative `3.060070207e-3`, direct max error
     `1.488548031e-5`, tight overclaim rejected, exact-dyadic cross-check at 7
     targets. Scope: the conservative local Taylor term dominates the bound.
   - `tools/kessler_equilibrium.rs`: real 72-shell MASTER-8 interval transport
     over 14,577 real objects; spectral radius `[1.000414094779,
     1.021977824830]` (growth certified), collapse year bracket `[147, 7869]`,
     computed with fixed-endpoint monotone interval powers and verified
     multi-year population checkpoints; real breakup debris snapshots give
     tracked surviving fragment counts (Fengyun-1C 1993, Cosmos-2251 581,
     Iridium-33 108, Cosmos-1408 2), so max observed 1993 is a data-backed
     yield lower bound: calibrated scenario yield `[1993, 3000]`, spectral
     radius `[1.000842292669, 1.021977824830]`, collapse year `[147, 3874]`;
     exact-dyadic Collatz cross-check passes; decay sanity certified,
     perturbed straddle classified `undecided` and rejected. Real object-size
     evidence comes from pinned CelesTrak SATCAT RCS data
     (`data/catalog/satcat_rcs.csv`, 14,577 rows matched, 2,968 with RCS):
     RCS-equivalent area diameter `d_eq = 2*sqrt(RCS/pi)` debris IQR and all
     3,402,136 pairwise diameter sums give an evidence-backed HBD scenario
     `[0.229713362, 0.349121462] m`, rho `[1.004521999238, 1.016737847838]`,
     collapse years `[193, 724]`, strictly inside the declared envelope. Scope:
     RCS is median radar cross-section, not physical size and
     orientation-dependent; the scenario is an RCS-equivalent-diameter
     bracket, not a confidence interval. The declared main bracket `[147, 7869]`
     uses the declared HBD/yield envelope.
   - `tools/certified_avoidance.rs`: interval 3D nonlinear two-body + J2 RK4
     branch-and-bound for an eccentric inclined chief (`a=6900 km`, `e=0.01`,
     `cos i=0.6`) over a 3D burn grid and 6D uncertainty box; certified plan
     `dv=(20,20,8) m/s` (`29.394 m/s`), minimum clearance `1524.041 m >=
     1500 m`, nominal-only plan rejected at `1485.075 m` upper bound,
     impossible threshold/invalid box exit nonzero; exact-dyadic cross-check
     confirms final and rejected plans. Scope: certified only under the
     declared 3D two-body+J2 model and uncertainty box, not operational
     conjunction screening.
   - `tools/malicious_screen.rs`: three-operator authenticated screening with
     SHA-256 pairwise MACs, commitments, transcript binding and verified abort
     proofs; wrong-key, active cheater 1, equivocation (valid two-MAC proof),
     drop and transcript tamper all rejected.
   - `tools/catalog_shards.rs`: 14,577 real objects over 8 reversible shards
     with 7×64-object seams (15,025 records), reversible roundtrip max|Δ| 0,
     seam continuity 0, 5-of-8 Shamir threshold attestation over 2^61-1 (4
     shares rejected), shard-3 tamper and shard-5 drop detected and recovered
     with zero seam delta.
   - `tools/certified_pc_screen.rs`: catalog-wide interval Foster–Estes P_c
     screen over 14,577 objects and 23,234 pairs within 50 km under a declared
     isotropic 5 km TLE-epoch covariance and 5 m HBR; total P_c bounds
     `665.026277642..666.336485203 ppm`, certified top-16 ranking with strict
     separation and pinned SHA-256 digests, invalid inputs rejected. Scope:
     declared covariance/HBR model over catalog-epoch Kepler positions, not
     fitted CDM covariance or TLE propagation uncertainty.
   - `tools/exact_dyadic.rs`: shared 120-bit exact dyadic interval backend used
     for independent exact cross-checks in certified OD/FMM/avoidance/Kessler
     and tested by `make prove_exact_dyadic`.
   - `make prove_negative_inputs` checks malformed JSON/decimals, NaN and
     missing fields across proof tools; `make check_receipts` regenerates and
     validates the receipt blocks in README.md and this brief from proof logs.

## Independent verification results

This table is generated from proof logs; `make check_receipts` fails if it drifts.

<!-- RECEIPTS:BEGIN NASA_RESULTS -->
| Check | Result | Source |
| --- | ---: | --- |
| EGM96 gravity degree/order | 36 | `artifacts/logs/op_hifi.log` |
| NRLMSISE-00 density at 400 km | msis_density_400km_kg_m3 2.595232e-12 | `artifacts/logs/op_hifi.log` |
| Orekit 24 h RMS, drag off (8 satellites), km | 2.507460 | `artifacts/logs/op_hifi.log` |
| Orekit 24 h RMS, simple exponential drag, km | 2.507473 | `artifacts/logs/op_hifi.log` |
| Orekit 24 h RMS, NRLMSISE-00 drag, km | 5.046825 | `artifacts/logs/op_hifi.log` |
| NASA CARA CDM recomputed full Foster-Estes P_c, ppm | 162.214 | `artifacts/logs/op_hifi.log` |
| NASA CARA CDM parsed self-consistency P_c, ppm | 160.123 | `artifacts/logs/op_hifi.log` |
| NASA CARA published P_c, ppm | 160.100 | `artifacts/logs/op_hifi.log` |
| FMM validation relative RMS (N=4096) | 0.000039 | `artifacts/logs/op_fmm.log` |
| FMM 50,000-object speedup vs measured direct | 13.36 | `artifacts/logs/op_fmm.log` |
| Real catalog screened | 14577 | `artifacts/logs/op_crash.log` |
| MASTER-8 reference shell flux, 800+/-50 km | 4.319465e-5 | `artifacts/logs/op_crash.log` |
| CRASH clock, 10k sats x 10 m2 at 800+/-50 km, years | 0.231510 | `artifacts/logs/op_crash.log` |
| Zero-float certified FE Pc, synthetic case, ppm | 26241.281866210 / 26241.281866211 | `artifacts/logs/certified_fe.log` |
| Certified Krawczyk OD contraction (ISS, radar geometry, sigma box) | 0.621928344214 | `artifacts/logs/certified_od.log` |
| Certified OD exact-dyadic contraction upper | 6.2192834421047821e-1 | `artifacts/logs/certified_od.log` |
| Recorded SLR OD fit RMS, GRACE-FO-1, km | 0.000560223 | `artifacts/logs/recorded_od.log` |
| Recorded SLR OD Krawczyk contraction | 0.857797822632 | `artifacts/logs/recorded_od.log` |
| Kessler RCS scenario collapse year bracket | 193 / 724 | `artifacts/logs/kessler_equilibrium.log` |
| Certified FMM rigorous error upper (50k sample) | 2.416375828e-3 | `artifacts/logs/certified_fmm.log` |
| Kessler spectral radius bracket (growth certified) | 1.000414094779 / 1.021977824830 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler collapse-year bracket (10x threshold) | 147 / 7869 | `artifacts/logs/kessler_equilibrium.log` |
| Certified avoidance clearance plan (box-certified), m | 1524.041 | `artifacts/logs/certified_avoidance.log` |
| Full-catalog reversible shards / objects / attestation | 8 / 14577 / shamir_5_of_8_over_2^61-1 | `artifacts/logs/catalog_shards.log` |
<!-- RECEIPTS:END NASA_RESULTS -->

## Reproduce

```bash
make build_ops
make prove_operational
make prove_certified_fe
make prove_certified_od
make prove_certified_fmm
make prove_kessler_equilibrium
make prove_certified_avoidance
make prove_orbit_j2_drag
make prove_malicious_screen
make prove_catalog_shards
make prove_exact_dyadic
make prove_certified_pc_screen
make prove_recorded_od
make prove_negative_inputs
make prove
make check_receipts
bash tests/make_audit_bundle.sh && bash tests/verify_audit.sh
```

`tools/orekit_validate/run.sh` regenerates the Orekit JSON when a JRE and the
Orekit jars are present. The committed `data/orekit/orekit_ref.json` lets the
offline proof compare against Orekit without downloading Java.

## Model scope notes

- The Orekit comparison uses EME2000/IERS 2010 and DE440 ephemerides. Our
  propagator uses EME2000→ITRF IAU-1976 precession, four-term IAU-1980
  nutation, GAST Earth rotation and analytic Sun/Moon positions with matching
  EGM96 36x36, SRP and NRLMSISE-00 settings. Measured 24 h position RMS vs
  Orekit: 2.507 km (nodrag), 2.507 km (simple_exp), 5.047 km (NRLMSISE-00).
  The remaining residual is the measured frame/ephemeris difference, not a fit;
  the frame model improved NRLMSISE-00 from 5.586 km but raised the drag-off
  residual from 2.139 km.
- Affine reversible `.cy` kernels are exact over their linear fixed-point maps
  and lower to zero-garbage gate netlists. `src/orbit_j2_drag.cy` is exact over
  integer nonlinear J2/drag handshakes on the Coyote VM (`uncall max|Δ| 0`), but
  the affine `rev_emit` emitter does not lower mul/div, so it is not claimed as
       a full-width structural Verilog/ANE netlist; the full-width signed-64-bit
     reversible gate plane from `tools/j2_gate_export.rs` (3,027,372 gates,
     68,675 wires, 8 vectors / 288 parity outputs including overflow/wrap) is
     exact for all signed 64-bit wrapping inputs with nonzero computed
     denominators and no `INT64_MIN / -1`, but has no ANE plane or adiabatic
     certificate.
- Certified OD observations use real ground-radar station geometry (WGS84
  stations, GMST rotation, topocentric range/range-rate and east/north
  direction cosines) around the offline Orekit nodrag 6 h ISS reference state
  propagated two-body backward to the pass epoch under the declared discrete
  two-body RK4 model. The measurement box includes the declared sensor sigmas
  plus station-position (0.01 km), station-direction (6.667e-5), UT1 (0.002 s)
  and step-doubling RK4 truncation error terms. The Krawczyk inclusion with
  box-scaled contraction certifies existence and uniqueness of the state for
  every measurement in that declared box; the truth image is checked inside the
  box, a 2-sigma perturbation and tampered observations are rejected, and the
  10° elevation mask is interval-certified over the whole initial box. An
  independent exact-dyadic AD path verifies the RK4 state, observation map,
  Jacobian, 6×6 Gram inversion, left inverse and Krawczyk contraction/inclusion
  (station nominal coordinates converted from f64 to dyadic); modeled radar
  geometry, not recorded radar tracks is used here, and the residual
  two-body-vs-full-model discrepancy beyond the declared terms is not
  certified. Recorded tracking is separately certified in
  `tools/recorded_od.rs`: real EUROLAS/EDC SLR normal points for GRACE-FO-1
  (2026-05-13, 56 range measurements, 3 stations, pinned SHA-256), fit RMS
  0.000560223 km, Krawczyk contraction 0.857797822632, inclusion certified;
  scope is a short range-only two-body+J2 laser-ranging pass, not radar or
  full-force operational OD. Certified FMM is a cell-to-cell degree-2 local-expansion
  interval FMM with rigorous source truncation and a conservative local Taylor
  box remainder; the exact-dyadic cross-check covers 7 targets. Certified
  avoidance is box-certified only under the declared 3D two-body+J2 dynamics
  and 6D uncertainty box. The Kessler equilibrium operator is a linearized
  yearly transport model with declared calibration intervals (plus tighter
  observed-event and RCS-equivalent-diameter scenario brackets), but the main
  bracket remains declared-envelope based; it is not a fitted full nonlinear
  fragmentation model. The catalog-wide P_c
  screen certifies bounds under declared covariance/HBR over catalog-epoch
  Kepler positions, not fitted CDM covariance or TLE propagation uncertainty.
- Nonlinear operational physics, full Foster–Estes and the operational FMM run
  in the native Rust engines; zero-float certified FE bounds and interval
  branch-and-bound avoidance are separate certificate layers.
- TLE/SGP4 comparison differences reflect SGP4 mean-element/B* drag versus
  numerical full-force propagation; they are reported as a model-to-model
  cross-check, not tuned away.

## Data provenance

- EGM96 36x36: `data/egm/egm96_36x36.txt` (EarthByte/GMT mirror of the CDDIS
  EGM96 coefficient file, first 36 degrees).
- Space weather: `data/sw/SW-Last5Years.csv` (CelesTrak/NOAA SWPC, fetched
  2026-12-18) and Orekit CSSI `SpaceWeather-All-v1.2.txt` for the Orekit
  reference.
- Real TLEs: `data/catalog/README.md` lists every CelesTrak group, URL, fetch
  date and object count.
- MASTER-8 curve: ESA Annual Space Environment Report I10R1 (2026-09-08),
  Figure 2.10, vector-digitized; calibration details in
  `data/catalog/README.md`.
- CelesTrak SATCAT RCS subset: `data/catalog/satcat_rcs.csv`, filtered from
  `https://celestrak.org/pub/satcat.csv` fetched 2026-12-27 to the 14,577
  catalog NORAD IDs; RCS in m² (median radar cross-section, not physical size);
  provenance in `data/catalog/README.md`.
- Recorded SLR observations: `data/observations/gracefo1_20260513.np2`,
  verbatim EUROLAS/EDC CRD v2 normal point file for GRACE-FO-1 fetched
  2026-12-27; provenance and station coordinates in
  `data/observations/README.md`.
- NASA CARA CDM: Appendix N, NASA/SP-20205011318 Rev 2 Vol 2, extracted to
  `data/cdm/cara_icon_2022.cdm`.
- Orekit: ESA Orekit 12.1.2 + Hipparchus 3.1 + orekit-data; Java harness in
  `tools/orekit_validate/OrekitValidate.java`.
