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
     snapshots. The full-width gate plane is emitted by the general 64-bit
     Mul/Div lowering in `coyote-apple` `rev_emit`: `3,492,171` gates
     (`1,739,446` Toffoli, `1,450,501` CNOT, `302,224` NOT), `632,953` wires,
     `630,649` clean ancillas, zero garbage, Landauer `0.0 J`, adiabatic
     certificate `pass`, `128` verified roundtrips, `assign_per_gate=1`, and
     Verilog-vs-Coyote-VM and oracle parity on `288` outputs across `8` vectors
     (`tools/j2_gate_export.rs`; `artifacts/certs/orbit_j2_drag_gate_energy_cert.json`).
     The gate plane is exact for signed 64-bit wrapping inputs with nonzero
     computed denominators and no `INT64_MIN / -1`. A separate nonlinear fp16
     ANE J2 quadrupole plane runs on `e5rt` (`tools/ane_orbit`, `make
     prove_ane_j2`): 32 lanes, elementwise squares, conv reductions and 3
     Newton inverse-square-root iterations; 5 vectors / 15 components match CPU
     fp64 to max abs error `1.175100162e-6` and max rel error `2.252604830e-3`,
     with HWX emitted. This is approximate fp16, not an exact-64-bit plane or a
     latency claim.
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
     contraction `0.621928351028`, position radius `2.450042 km`, velocity
     radius `0.023645 km/s`, truth-in-box, out-of-sigma and tampered
     observations rejected. An independent 120-bit exact-dyadic AD path
     re-evaluates the RK4 state and radar observation map over the box, the
     6×6 Gram inversion, sigma-weighted left inverse C, and Krawczyk
     contraction/inclusion (`exact_contraction_upper 6.2192835102484519e-1`,
     exact left-inverse residual `< 4.4e-27`). Station nominal WGS84 coordinates
     are parsed directly from their decimal source strings into dyadic
     intervals (`certified_od_station_coords_exact 1`,
     `certified_od_station_source_decimal_strings 1`,
     `certified_od_station_containment_negative 1`). Scope: modeled radar
     geometry under the declared measurement/model-error box; recorded radar
     tracking is fitted by `tools/recorded_radar.rs`, and recorded SLR ranges
     are certified by `tools/recorded_od.rs`.
   - `tools/recorded_od.rs`: certified OD on real recorded EUROLAS/EDC SLR
     normal points for GRACE-FO-1 (NORAD 43476, 2026-05-13, 56 range
     measurements from SISL/TKBL/CHAL, pinned file SHA-256
     `f346bd7e5ba2bd187feee7dcf3300f19f67a6c278a0a4bd1a5543bf859547e3d`), fit
     RMS `0.000560223 km`, max `0.001687097 km`, declared range box
     `±0.0025 km` plus station/UT1 terms, Krawczyk contraction
     `0.857797831130`, inclusion certified, station coordinates parsed exactly
     from decimal source strings (`recorded_od_station_coords_exact 1`),
     missing/tampered files rejected. Scope: real recorded laser ranges; short
     4.2-minute range-only two-body+J2 pass.
   - `tools/recorded_radar.rs`: real recorded EISCAT Tromsø UHF radar track of
     PROBA-1 (NORAD 26958, 2010-12-01, 4 epochs / 16 observables: range,
     range-rate, azimuth, elevation; pinned data SHA-256
     `b8e0b55f678a3e8b10fa7f451b1de216b1864dbba82a24248df8dd9025f029ba` and
     pinned source talk/paper SHA-256); f64 Levenberg–Marquardt fit under
     two-body+J2 interval RK4 with f64 WGS84/ECEF station geometry; fit RMS range
     `2.678951 m`, max range `4.652331 m`, RMS range-rate `0.157605 m/s`, all
     observations within the declared sigma box. Missing/tampered files
     rejected. The outward-rounded interval Krawczyk operator is certified on the
     recorded central observable values (`recorded_radar_interval_krawczyk_inclusion 1`,
     `recorded_radar_krawczyk_observable_mode recorded_central_values`,
     contraction `0.574298780359`); the declared sigma/model-error residual box
     is checked separately.
   - `tools/recorded_slr_full.rs`: multi-orbit real SLR fit on 179 LAGEOS-1
     normal points from 8 ILRS stations over 30 pass segments / 137,583.132 s
     (38.218 h, multiple 225.3-minute orbits) using two pinned files; f64
     Gauss-Newton fit under interval RK4 with two-body+J2+Sun/Moon+SRP; RMS
     `0.037008931 km`, max `0.107447742 km`, all observations within the
     declared 0.150 km sigma box. Missing/tampered files rejected. The full arc
     is certified by interval multiple-shooting Krawczyk on the projected normal
     equations plus continuity constraints: 236 shooting segments (max 1800 s),
     1416 unknowns / 1416 equations, projected-normal-equation system
     (`recorded_slr_full_krawczyk_projected_normal_equations 1`), contraction
     `0.000156723778`, full-arc inclusion
     `recorded_slr_full_interval_krawczyk_full_arc 1`. The declared sigma box
     residual check is separate; this is not a raw 179-equation exact-root
     certificate.
   - `tools/certified_fmm.rs`: cell-to-cell degree-2 local-expansion interval
     FMM with rigorous source remainder `M*rho^3*(4-3*rho)/(1-rho)^2/R^2` plus
     degree-3 local Taylor box remainder; all 512 moderate targets + all 32
     stratified targets of a 50,000-object LEO shell vs exact interval direct
     sum; 127,255 M2L interactions, max rho `0.049659`, rigorous absolute error
     bound `2.416375828e-3`, relative `3.060070207e-3`, direct max error
     `1.488548031e-5`, tight overclaim rejected; exact-dyadic cross-check
     covers all 544 evaluated targets in parallel threads
     (`certified_fmm_exact_targets 544`, `certified_fmm_exact_all_targets 1`).
     Scope: the conservative local Taylor term dominates the bound.
   - `tools/kessler_equilibrium.rs`: real 72-shell nonlinear quadratic
     shell-fragmentation model over 14,577 real objects, calibrated with real
     object-size data: GCAT physical payload dimensions
     (`data/catalog/gcat_sizes.csv`, 14,577 rows, pinned SHA-256) enter as a
     rectangular box mean isotropic projected area `A = (L*D + L*S + D*S)/2`
     with hard-body equivalent diameter `d_eq = 2*sqrt(A/pi)` and per-dimension
     ±10% / ±20% GCAT flag intervals (median `9.046167 m`); SATCAT debris RCS
     is converted through the NASA SEM Mie table (`data/catalog/nasa_sem_mie.csv`,
     pinned SHA-256; 5/25/50/75/95% quantiles `0.080879 / 0.108931 / 0.130270 /
     0.154881 / 0.303936 m`). The 73 debris without RCS are bounded by measured
     debris in their own 25 km shell (all 73 shell-local, 0 global fallbacks),
     and MASTER-8 shell weights are intervals. Per-shell pair collision
     cross-section `π/2 (E[d²] + E[d]²)` spans `0.005594958030..272.529462847370 m²`.
     Yield interval `[1993, 3000]` has an observed lower bound (max surviving
     tracked breakup cloud 1993; Fengyun-1C 1993, Cosmos-2251 581, Iridium-33
     108, Cosmos-1408 2) and a declared upper cap 3000. Nonlinear quadratic map
     `n_i' = n_i + q_self_i n_i^2 + q_adj_{i-1} n_{i-1}^2 + q_adj_{i+1} n_{i+1}^2`
     is coordinatewise monotone for this yield interval and certifies collapse
     years in `[1, 3]` at the declared `10×` threshold by monotone interval
     endpoint iteration. The linear sensitivity is the true tangent Jacobian at
     `n0`: Collatz–Wielandt spectral radius `[7.216057926218, 19.963038511042]`
     (growth certified), collapse `[1, 3]`, exact-dyadic cross-check and
     exact-dyadic principal-block lower bound. Exact-dyadic Collatz cross-check
     passes; decay sanity certified; perturbed straddle classified `undecided`
     and rejected; GCAT/SEM parser self-checks reject 7 / 6 invalid fixtures, and
     malformed GCAT/SEM files are rejected in `make prove_negative_inputs`.
     Retention: legacy declared-envelope `[74, 3796]` and SATCAT
     RCS-equivalent-diameter `[386, 1444]` tangent-linear brackets are
     sensitivity comparisons only. Scope: every collision produces the
     calibrated >10 cm yield, fixed local 0.70/0.15/0.15 shell coupling, no
     cross-shell collisions and no fragment lifetimes; declared per-shell size
     uncertainties.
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
| Certified Krawczyk OD contraction (ISS, radar geometry, sigma box) | 0.621928351028 | `artifacts/logs/certified_od.log` |
| Certified OD exact-dyadic contraction upper | 6.2192835102484519e-1 | `artifacts/logs/certified_od.log` |
| Recorded SLR OD fit RMS, GRACE-FO-1, km | 0.000560223 | `artifacts/logs/recorded_od.log` |
| Recorded SLR OD Krawczyk contraction | 0.857797831130 | `artifacts/logs/recorded_od.log` |
| Recorded radar OD fit RMS range, PROBA-1 EISCAT, m | 2.678951 | `artifacts/logs/recorded_radar.log` |
| Recorded radar OD fit RMS range-rate, m/s | 0.157605 | `artifacts/logs/recorded_radar.log` |
| Recorded radar OD Krawczyk inclusion / contraction | 1 / 0.574298780359 | `artifacts/logs/recorded_radar.log` |
| Recorded SLR multi-orbit fit RMS, LAGEOS-1, km | 0.037008931 | `artifacts/logs/recorded_slr_full.log` |
| Recorded SLR multi-orbit Krawczyk contraction / full arc | 0.000156723778 / 1 | `artifacts/logs/recorded_slr_full.log` |
| ANE nonlinear fp16 J2 plane parity / max abs err | 1 / 1.175100162e-6 | `artifacts/logs/ane_j2_plane.log` |
| Kessler nonlinear quadratic fragmentation collapse year bracket | 1 / 3 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler RCS scenario collapse year bracket | 386 / 1444 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler calibrated data-model collapse year bracket | 1 / 3 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler legacy declared-envelope collapse year bracket | 74 / 3796 | `artifacts/logs/kessler_equilibrium.log` |
| Certified FMM rigorous error upper (50k sample) | 2.416375828e-3 | `artifacts/logs/certified_fmm.log` |
| Kessler spectral radius bracket (growth certified) | 7.216057926218 / 19.963038511042 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler collapse-year bracket (10x threshold) | 1 / 3 | `artifacts/logs/kessler_equilibrium.log` |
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
make prove_ane_j2
make prove_malicious_screen
make prove_catalog_shards
make prove_exact_dyadic
make prove_certified_pc_screen
make prove_recorded_od
make prove_recorded_radar
make prove_recorded_slr_full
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
  integer nonlinear J2/drag handshakes on the Coyote VM (`uncall max|Δ| 0`), and
  the general 64-bit Mul/Div lowering in the `coyote-apple` `rev_emit` compiler
  emits its full-width signed-64-bit reversible NOT/CNOT/Toffoli gate plane:
  `3,492,171` gates (`1,739,446` Toffoli, `1,450,501` CNOT, `302,224` NOT),
  `632,953` wires, `630,649` clean ancillas, zero garbage, Landauer `0.0 J`,
  adiabatic certificate `pass`, `128` verified roundtrips, `assign_per_gate=1`,
  and Verilog/oracle parity on `288` outputs across `8` vectors including
  overflow/wrap. It is exact for all signed 64-bit wrapping inputs with nonzero
  computed denominators and no `INT64_MIN / -1`. A separate nonlinear fp16 ANE
  J2 quadrupole plane runs on `e5rt` (`make prove_ane_j2`): 32 lanes,
  elementwise squares, conv reductions and 3 Newton inverse-square-root
  iterations; 5 vectors / 15 components match CPU fp64 to max abs error
  `1.175100162e-6` and max rel error `2.252604830e-3`, with HWX emitted. It is
  approximate fp16, distinct from the exact 64-bit gate plane, and makes no
  latency claim.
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
  Jacobian, 6×6 Gram inversion, left inverse and Krawczyk contraction/inclusion;
  station nominal WGS84 coordinates are parsed exactly from their decimal source
  strings into dyadic intervals (`certified_od_station_coords_exact 1`,
  `certified_od_station_containment_negative 1`). Recorded tracking is covered
  separately: `tools/recorded_od.rs` certifies real EUROLAS/EDC SLR normal points
  for GRACE-FO-1 (2026-05-13, 56 ranges, 3 stations, pinned SHA-256), fit RMS
  `0.000560223 km`, Krawczyk contraction `0.857797831130`, inclusion certified,
  exact-decimal station geometry; `tools/recorded_radar.rs` uses f64 WGS84/ECEF
  station geometry and fits real EISCAT UHF
  radar observations of PROBA-1 (4 epochs / 16 observables, two-body+J2, RMS
  range `2.678951 m`, range-rate `0.157605 m/s`, all observations in declared
  box; interval Krawczyk on recorded central observable values, inclusion `1`,
  contraction `0.574298780359`, sigma box residual checked separately); and
  `tools/recorded_slr_full.rs` fits 179 LAGEOS-1 normal points over 8 stations /
  38.218 h (two-body+J2+Sun/Moon+SRP, RMS `0.037008931 km`, max `0.107447742 km`;
  236 shooting segments / 1416 unknowns projected-normal-equation interval
  Krawczyk, contraction `0.000156723778`, full-arc inclusion `1`; sigma box
  residual checked separately). Certified FMM is a
  cell-to-cell degree-2 local-expansion interval FMM with rigorous source
  truncation and a conservative local Taylor box remainder; the exact-dyadic
  cross-check covers all 544 evaluated targets. Certified avoidance is
  box-certified only under the declared 3D two-body+J2 dynamics and 6D
  uncertainty box. The Kessler main model is nonlinear quadratic shell
  fragmentation using GCAT box projected-area payload equivalent diameters,
  NASA SEM debris RCS equivalent diameters, shell-local missing-RCS bounds,
  interval MASTER-8 weights and observed-lower/declared-upper yield
  `[1993, 3000]`, with monotone interval endpoint collapse bracket `[1, 3]`
  years; the true tangent-Jacobian linear sensitivity has spectral radius
  `[7.216057926218, 19.963038511042]` and collapse `[1, 3]` years (legacy
  declared-envelope and RCS-equivalent sensitivity brackets retained). It
  assumes every collision produces the calibrated >10 cm yield with fixed
  local 0.70/0.15/0.15 shell coupling and omits cross-shell collisions and
  fragment lifetimes. The
  catalog-wide P_c screen
  certifies bounds under declared covariance/HBR over catalog-epoch Kepler
  positions, not fitted CDM covariance or TLE propagation uncertainty.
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
  `data/observations/README.md`. LAGEOS-1 multi-orbit files
  `data/observations/lageos1_20261225.np2` and `lageos1_20261226.np2` (179
  normal points, 8 stations, 38.218 h) with provenance in
  `data/observations/SLR_FULL_README.md`.
- Recorded radar observations: `data/observations/eiscat_proba1_20101201.csv`,
  four real EISCAT Tromsø UHF radar observations of PROBA-1 (2010-12-01,
  range/range-rate/azimuth/elevation), with pinned source talk/paper SHA-256 and
  station provenance in `data/observations/RADAR_README.md`.
- Object-size data: `data/catalog/gcat_sizes.csv` (GCAT physical payload
  length/diameter/span for all 14,577 catalog objects) and
  `data/catalog/nasa_sem_mie.csv` (NASA Size Estimation Model Mie RCS-to-size
  table), pinned SHA-256 and provenance in `data/catalog/README.md`.
- NASA CARA CDM: Appendix N, NASA/SP-20205011318 Rev 2 Vol 2, extracted to
  `data/cdm/cara_icon_2022.cdm`.
- Orekit: ESA Orekit 12.1.2 + Hipparchus 3.1 + orekit-data; Java harness in
  `tools/orekit_validate/OrekitValidate.java`.
