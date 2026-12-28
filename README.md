# orbit-rev

Real-time, exact-reversible 3D orbital mechanics and Kessler-syndrome space-debris collision prediction and avoidance engine in pure `coyote-apple` (`.cy`) kernels and Rust. It runs the forward orbital propagator, the adjoint orbital-parameter fitter and every reversible gate netlist on bare Apple Neural Engine silicon (`HWX/e5rt` through `mil_infer` with wired IOSurface buffers), with zero Python, zero CoreML, and zero external scientific libraries. `ffmpeg` is used only to encode the demo MP4.

Every affine reversible kernel passes `check`, `revcheck` with `max|Δ| 0.000000`, `rev_emit` with `garbage_bits_max 0` and `landauer_floor_joules 0.0` (`0.000e0 J`), structural Verilog with exactly one `assign` per gate, and bit-exact three-plane parity (`Verilog sim == Coyote VM == HWX/e5rt ANE`). The nonlinear fixed-point J2+drag kernel `src/orbit_j2_drag.cy` passes `check`, `revcheck` (2 pairs, `max|Δ| 0.000000`) and exact CPU `uncall` rewind. Its full 64-bit gate plane is emitted by the general 64-bit `rev_emit` lowering in `coyote-apple`: 3,492,171 gates (`1,739,446` Toffoli, `1,450,501` CNOT, `302,224` NOT), 632,953 wires, 630,649 clean ancillas, zero garbage, Landauer `0.0 J`, adiabatic energy certificate `pass`, and Verilog/oracle parity on 8 vectors / 288 outputs (`tools/j2_gate_export.rs`). The netlist is exact for all signed 64-bit wrapping inputs with nonzero computed denominators and no `INT64_MIN / -1`. The ANE `mil_infer` path also executes a separate nonlinear fp16 J2 quadrupole plane on `e5rt` (32 lanes, elementwise squares, conv reductions, Newton inverse-square-root with 3 iterations; 5 vectors / 15 components match CPU fp64 to max abs error `1.175100162e-6` and max rel error `2.252604830e-3`, HWX emitted, `make prove_ane_j2`). This is an approximate fp16 plane, distinct from the exact signed-64-bit gate plane above.

## Quick start

```sh
make build                      # build generator, UDP receiver, witness tool, renderer, ANE + Verilog tools
make gen                        # regenerate all .cy modules, fixtures and 4 MiB constant state
make prove                      # run every fail-closed proof harness and render the demo
```

`COYOTE` overrides the `coyote-apple` binary path (default `$HOME/coyote-apple/target/release/coyote-apple`). `FFMPEG` overrides the demo encoder path.

## Proof targets

```sh
make prove_orbit                # 3D Kepler-splitting symplectic propagator, invariants, thruster burn, UDP radar receiver
make prove_debris_rewind        # Kessler conjunction prediction, avoidance burn, zero-checkpoint root-cause rewind
make prove_orbit_revtrain       # drag/J2 adjoint revtrain, 4 MiB constant state, exact uncall unlearning
make prove_enc_conjunction      # blind garbled conjunction screening + differential-privacy budget
make prove_constellation_mesh   # 1,024-object LEO constellation across two SHA-256 witnessed shards
make prove_ane_latency          # 10,000-tick wired-IOSurface ANE tail-latency gates
make prove_verilog              # structural Verilog, Landauer certificates, three-plane parity
make prove_quantization_bounds  # fixed-point unit scaling, 64-tick LEO/ECC/MEO drift and lattice bounds
make build_ops                  # build operational engines: hifi_orbit, fmm_catalog, crash_model
make prove_operational          # high-fidelity physics, full Foster-Estes, FMM/catalog, debris flux
make prove_certified_fe         # zero-float dyadic/rational locked Foster-Estes bounds
make prove_certified_od         # outward-rounded 6D interval Krawczyk orbit-determination box
make prove_certified_fmm        # interval octree FMM rigorous error remainder + direct sample
make prove_kessler_equilibrium  # nonlinear quadratic shell fragmentation, linear sensitivity, rho bounds, collapse brackets
make prove_certified_avoidance  # interval branch-and-bound certified collision-free burn plan
make prove_orbit_j2_drag        # nonlinear reversible J2 quadrupole + drag kernel, exact uncall rewind
make prove_ane_j2               # nonlinear fp16 J2 quadrupole plane on ANE/e5rt with measured CPU parity
make prove_malicious_screen     # three-operator blind screening + active-cheater/equivocation abort proofs
make prove_catalog_shards       # 14,577-object sharding, 5-of-8 threshold attestation, Byzantine rollback
make prove_exact_dyadic         # shared 120-bit exact dyadic interval backend self-test
make prove_certified_pc_screen   # catalog-wide interval Foster-Estes P_c bounds + ranked top-16
make prove_recorded_od          # certified OD on real recorded SLR normal points (GRACE-FO-1)
make prove_recorded_radar       # real EISCAT UHF radar track fit (PROBA-1, range/range-rate/az/el)
make prove_recorded_slr_full    # multi-orbit LAGEOS-1 SLR fit over 8 stations / 38 h
make prove_negative_inputs      # malformed/NaN/missing-input fail-closed checks for every proof tool
make check_receipts             # regenerate doc receipt blocks from logs and fail on drift
make audit_bundle               # export self-contained artifacts/audit/ with SHA256SUMS.txt
make verify_audit               # offline audit using only Rust/Unix tools (no coyote, no ANE)
make demo                       # render and decode-check demo/orbit_rev_showcase.mp4 (1080p30)
make demo_hq                    # render the 4K60 cinematic film + soundtrack (demo/orbit_rev_showcase_4k60.mp4)
make prove                      # all of the above
```

## Architecture

| Path | Purpose |
| --- | --- |
| `src/orbit_symplectic.cy` | 3D integer Kepler-splitting symplectic propagator (`sx..svz`, `dx..dvz`): central-body `kepler_drift`, equal-and-opposite `gravity_kick`, reversible `step`, XOR phase-space `encounter_switch`, `apply_thruster_burn`, `conjunction_check`. Preserves the discrete quadratic orbital energy, total linear momentum and total angular momentum exactly (`energy_step_delta 0`, `energy_drift 0`, `momentum_delta 0`, `angular_momentum_delta 0`), with bit-exact `uncall` rewind. |
| `src/debris_rewind.cy` | Kessler-syndrome debris conjunction engine: satellite plus two breakup fragments, forward screening over a 24-tick horizon, autonomous `delta_v_burn` avoidance at tick 13, and zero-checkpoint backward root-cause rewind with `stored_snapshots 0` that locates the exact debris breakup origin `(7,-5,3)` at epoch 0 (`max|Δ| = 0`). |
| `src/orbit_revtrain.cy` | Constant-memory (`4 MiB`) on-chip ANE `revtrain` atmospheric-drag and J2 harmonic orbit-determination fitter: adjoint alignment, SALC log-cosh encoding, Tikhonov + blocky TV regularization, drag/J2 gradient updates and bit-exact `uncall` unlearning back to birth orbital parameters (`unlearn_max_delta 0`). |
| `src/enc_conjunction.cy` | Blind multi-operator conjunction screening (`coyote-apple enc_rev`) over 31 fields: garbled B-plane projection, encrypted 2x2 covariance accumulation, Padé 2/2 comparison and full 2D Foster–Estes host evaluation; zero wrong-key label collisions and a randomized-response differential-privacy schedule that fails closed over budget. |
| `src/constellation_mesh.cy` | 1,024-object LEO constellation + debris cloud split across two mutually-witnessed `meshnode` shards (512 objects each, two objects packed per lane, 256 packed lanes per shard) with a 64-object seam, SHA-256 boundary continuity witness, and single-bit tamper detection. |
| `src/orbit_j2_drag.cy` | Nonlinear fixed-point reversible J2 quadrupole + atmospheric momentum-bath drag kernel (36 fields: nine duplicated coordinate lanes per axis so products avoid read fan-out, three velocity lanes, three drag-bath lanes, three burn lanes). Uses integer mul/div shears; passes `check`, `revcheck` (2 pairs, `max|Δ| 0`) and CPU `uncall` rewind over 512 burn ticks and 4,096 long-horizon ticks with zero snapshots. `tools/j2_gate_export.rs` invokes the general 64-bit `rev_emit` compiler lowering and emits the full-width signed-64-bit gate netlist and structural Verilog plane (3,492,171 gates, 1,739,446 Toffoli, 1,450,501 CNOT, 302,224 NOT; 632,953 wires, 630,649 ancillas; garbage 0, Landauer 0, adiabatic cert pass, Verilog-vs-VM and oracle parity 288 outputs on 8 vectors, 128 verified roundtrips). The ANE `mil_infer` path also runs a nonlinear fp16 J2 quadrupole plane on `e5rt` (32 lanes, elementwise squares, conv reductions, 3 Newton inverse-square-root iterations; 5 vectors / 15 components match CPU fp64 to max abs error `1.175100162e-6` and max rel error `2.252604830e-3`, HWX emitted, `make prove_ane_j2`). It is approximate fp16, not the exact signed-64-bit gate plane. |
| `src/multiparty_screen.cy` | Three-operator blind conjunction screening (`@enc rev multiparty_screen`) over 13 fields: additive shares for operators A/B/C, labels 60/14/27, miss² threshold check at 64; `enc_rev` `faithful=true inverse_labels=true`, zero wrong-key collisions (9,729 gates / 109,752 probes) and exact `uncall` rewind. |
| `tools/gen_orbit.rs` | Deterministic pure-Rust generator for all `.cy` sources, matrices, vectors, VM wrappers and the 4 MiB state file. |
| `tools/ane_orbit/` | Bare `HWX/e5rt` builder, single-tick parity runner, 10,000-tick wired-IOSurface benchmark (`bench`) and 4 MiB constant-state graph check (`wallcheck`). |
| `tools/orbit_udp.rs` | Zero-allocation fixed-ring UDP space-surveillance radar telemetry receiver with CRC, token, replay, length and bounds rejection plus bit-exact orbital-state rollback. |
| `tools/orbit_witness.rs` | Pure-Rust mutual SHA-256 witness, seam-continuity check and single-bit tamper test for the two constellation shards. |
| `tools/hifi_orbit.rs` | Operational pure-Rust Cowell RK4 propagator: EGM96 36x36 spherical harmonics, EME2000→ITRF IAU-1976 precession + IAU-1980 nutation + GAST Earth rotation, NRLMSISE-00 thermosphere density driven by NOAA/SWPC space weather, co-rotating drag, SRP with shadow, Sun/Moon third-body; full 2D Foster–Estes probability, CCSDS CDM parser and Monte Carlo cross-check; validated against ESA Orekit 12.1.2. |
| `tools/fmm_catalog.rs` | Real 3D FMM (octree monopole/dipole/quadrupole + local expansion) validated against direct summation, measured 25k/50k benchmarks, 50 km screening, spatial hash checked against brute force, full 2D Foster–Estes for closest pair, and 14,577-object real TLE catalog scan. |
| `tools/crash_model.rs` | Calibrated altitude-resolved kinetic-theory orbital debris flux and CRASH-clock model over 14,577 unique real CelesTrak objects, 72 MASTER-8 25 km shells, population calibration and deterministic Monte Carlo expected-event check. |
| `tools/certified_fe.rs` | Zero-float dyadic/rational certified 2D Foster–Estes disk integral: exact rational input parsing, exact polynomial power series + disk moments, outward-rounded sqrt/exp enclosures, synthetic + NASA/CARA encounter-plane cases and invalid/tamper fail-closed checks. |
| `tools/certified_od.rs` | Outward-rounded interval RK4 two-body propagator + 6D interval Krawczyk operator using the offline Orekit nodrag 6 h ISS (NORAD 25544) reference state and real radar-site geometry; box includes sensor sigmas plus station-position, station-direction, UT1 and RK4 truncation error terms; certifies a box-scaled contraction and `K ⊂ int(X)` for the declared measurement box, truth-in-box, quantization containment and elevation mask, rejects out-of-sigma/tampered observations, and adds exact-dyadic verification of the RK4/observation Jacobian, 6×6 Gram inversion, sigma-weighted left inverse C and Krawczyk contraction (`exact_contraction_upper 6.2192835102484519e-1`, exact `K(X,Y) ⊂ int(X)`). Station nominal WGS84 coordinates are parsed from their source decimal strings exactly into dyadic intervals (`certified_od_station_coords_exact 1`, `certified_od_station_source_decimal_strings 1`, negative containment test `certified_od_station_containment_negative 1`). Scope: declared modeled radar geometry; recorded radar tracking is fitted separately in `recorded_radar` and recorded laser ranging is certified in `recorded_od`. |
| `tools/certified_fmm.rs` | Cell-to-cell degree-2 local-expansion interval FMM with rigorous source truncation remainder `M*rho^3*(4-3*rho)/(1-rho)^2/R^2` plus a conservative degree-3 local Taylor box remainder; all 544 evaluated targets (all 512 moderate-cloud targets plus all 32 stratified targets of a 50,000-object LEO shell) are checked against exact interval direct summation, with an exact-120-bit-dyadic cross-check covering all 544 targets in parallel threads (`certified_fmm_exact_targets 544`, `certified_fmm_exact_all_targets 1`); tight-bound overclaim rejected. |
| `tools/kessler_equilibrium.rs` | Validated 72-shell nonlinear quadratic fragmentation model built from MASTER-8 >10 cm profile, 14,577 real catalog objects, observed breakup survivors, GCAT physical payload dimensions (`data/catalog/gcat_sizes.csv`, 14,577 rows) and NASA SEM Mie RCS-to-characteristic-length calibration (`data/catalog/nasa_sem_mie.csv`) for debris. Payloads use a box mean-projected-area equivalent diameter `2*sqrt((L*D+L*S+D*S)/(2*pi))` with per-dimension ±10/20% GCAT flags (median `9.046167 m`); 73 missing-RCS debris use same-shell measured bounds (0 global fallbacks). Per-shell mean pair collision cross-sections span `0.005594958030..272.529462847370 m²`. Main nonlinear map `n_i' = n_i + q_self_i n_i^2 + q_adj_{i-1} n_{i-1}^2 + q_adj_{i+1} n_{i+1}^2` is coordinatewise monotone for yield `[1993, 3000]` (1993 observed lower bound, 3000 declared cap) and certifies collapse years in `[1, 3]` by monotone interval endpoint iteration. True tangent-Jacobian linear sensitivity gives Collatz–Wielandt spectral radius `[7.216057926218, 19.963038511042]`, certified growth, collapse `[1, 3]`; decay sanity and undecided-straddle rejection, GCAT/SEM invalid fixtures rejected (7 / 6). Legacy declared-envelope and SATCAT RCS tangent sensitivities give `[74, 3796]` and `[386, 1444]` years. Scope: every collision uses the calibrated yield, fixed local 0.70/0.15/0.15 shell coupling, no cross-shell collisions or fragment lifetimes. |
| `tools/certified_avoidance.rs` | Outward-rounded interval 3D nonlinear two-body + J2 RK4 branch-and-bound for an eccentric inclined chief over a 3D burn grid and 6D uncertainty box; certifies a 1,500 m clearance plan for every state in the declared box, rejects a nominal-only plan and rejects impossible thresholds/invalid boxes; exact-dyadic cross-check of the final and rejected plans. Scope: declared model and uncertainty box, not operational screening. |
| `tools/interval.rs` | Shared one-ulp outward-rounded f64 interval arithmetic used by `certified_od`, `certified_fmm`, `kessler_equilibrium` and `certified_avoidance`; checked division/sqrt and fail-closed invalid intervals. Cross-checked where stated by `tools/exact_dyadic.rs`. |
| `tools/exact_dyadic.rs` | Shared 120-bit exact dyadic interval backend (decimal parsing, outward sqrt/exp/ln/sin/cos, dual numbers) used for independent exact cross-checks in the certified proofs. |
| `tools/certified_pc_screen.rs` | Catalog-wide interval Foster–Estes P_c screen over 14,577 objects and 23,234 pairs within 50 km; certified top-16 ranking with pinned digests. |
| `tools/j2_gate_export.rs` | Compiler-backed full-width 64-bit gate-netlist exporter for the J2+drag kernel through `coyote rev_emit`: 3,492,171 gates, 632,953 wires, 630,649 ancillas, zero garbage, adiabatic energy certificate `pass`, Verilog-vs-VM and oracle parity on 288 outputs across 8 vectors, 128 verified roundtrips. |
| `tools/recorded_od.rs` | Certified OD on real recorded EUROLAS/EDC SLR normal points (GRACE-FO-1, 56 ranges, 3 stations, pinned SHA-256); two-body+J2 interval RK4, Gauss-Newton fit, Krawczyk inclusion, exact decimal-parsed station coordinates (`recorded_od_station_coords_exact 1`). Scope: recorded laser ranges, short range-only pass. |
| `tools/recorded_radar.rs` | Real recorded EISCAT Tromsø UHF radar track of PROBA-1 (NORAD 26958, 2010-12-01, 4 epochs / 16 observables: range, range-rate, azimuth, elevation; data SHA-256 `b8e0b55f…`, source talk/paper SHA pinned); f64 Levenberg–Marquardt fit under two-body+J2 interval RK4 with f64 WGS84/ECEF station geometry; fit RMS range `2.678951 m`, range-rate `0.157605 m/s`, all observations inside declared box, missing/tampered files rejected. Interval Krawczyk is certified on the recorded central observable values (`recorded_radar_interval_krawczyk_inclusion 1`, contraction `0.574298780359`); the declared sigma/model-error residual box is checked separately (`recorded_radar_obs_within_sigma_box 1`). |
| `tools/recorded_slr_full.rs` | Multi-orbit real SLR fit on 179 LAGEOS-1 normal points from 8 ILRS stations over 30 pass segments / 38.218 h (two pinned files); f64 Gauss-Newton fit with two-body+J2+Sun/Moon+SRP interval RK4; RMS `0.037008931 km`, max `0.107447742 km`, all observations within declared sigma box; missing/tampered files rejected. Full-arc interval Krawczyk on the projected normal equations plus continuity is certified: 236 shooting segments (max 1800 s), 1416 unknowns / 1416 equations, `recorded_slr_full_krawczyk_projected_normal_equations 1`, contraction `0.000156723778`, full-arc inclusion `1`. |
| `tools/malicious_screen.rs` | Three-operator authenticated screening protocol with SHA-256 pairwise MACs, commitments, transcript binding and verified abort proofs; tests wrong-key, active cheater, equivocation, drop and transcript-tamper rejection. |
| `tools/catalog_shards.rs` | Full 14,577-object catalog split over 8 reversible shards with fixed 64-object seam overlaps (15,025 records), SHA-256 witnesses, 5-of-8 Shamir threshold attestation over 2^61-1, Byzantine shard tamper/drop detection and exact seam rollback. |
| `data/egm/`, `data/tle/`, `data/cdm/`, `data/debris_catalog/`, `data/catalog/`, `data/orekit/`, `data/sw/`, `data/observations/` | EGM96 8x8/36x36 coefficients, real CelesTrak TLE snapshots + SGP4 reference states, NASA CARA CDM source extract, real 14,577-object catalog + MASTER-8 profile + SATCAT RCS subset + GCAT physical payload dimensions + NASA SEM Mie table, Orekit reference states, NOAA/SWPC space weather, pinned EUROLAS/EDC SLR normal points, EISCAT PROBA-1 radar observations, and LAGEOS-1 multi-orbit SLR normal points with provenance. |
| `tools/verilog_export/` | Structural Verilog emitter (`1 assign` per gate), gate-level simulator and thermodynamic Landauer certificate generator. |
| `demo/render.rs`, `demo/gfx.rs`, `demo/scenes.rs` | Pure-Rust raw RGB renderer (5x7 bitmap font, antialiased rings and glows, 3D orbital projection, per-pixel Earth sphere, exact map rewind trajectory) piped to `ffmpeg` for `demo/orbit_rev_showcase.mp4` (1080p30). |
| `demo/render_hq.rs`, `demo/hq/`, `demo/gen_font_atlas.swift` | 4K60 cinematic renderer: analytical antialiasing, CoreText font atlases, fbm Earth shader with clouds/city lights/atmosphere, nine worker threads with in-order frame delivery, procedural 48 kHz stereo soundtrack synth and H.264/AAC encode for `demo/orbit_rev_showcase_4k60.mp4`. |
| `tests/prove_*.sh` | Fail-closed harnesses for every proof gate, plus `prove_exact_dyadic.sh`, `prove_certified_pc_screen.sh`, `prove_negative_inputs.sh`, and `gen_doc_receipts.sh`/`check_receipts.sh` for machine-checked doc receipts. |

## Measured receipts

Recorded from this machine. Values come from `artifacts/` logs generated by the proof targets. The block below is regenerated from the logs by `make check_receipts`.

<!-- RECEIPTS:BEGIN README_RECEIPTS -->
| Receipt | Value | Source |
| --- | ---: | --- |
| Certified FE model | dyadic_interval_zero_float | `artifacts/logs/certified_fe.log` |
| Certified FE synthetic Pc lower / upper ppm | 26241.281866210 / 26241.281866211 | `artifacts/logs/certified_fe.log` |
| Certified FE NASA/CARA encounter-plane Pc lower / upper ppm | 183.087533623678 / 183.087533623679 | `artifacts/logs/certified_fe.log` |
| Certified FE synthetic width ppm | 0.000000000048 | `artifacts/logs/certified_fe.log` |
| Certified OD model | interval_krawczyk_two_body_rk4_radar_geometry | `artifacts/logs/certified_od.log` |
| Certified OD measurement scope | high_fidelity_orekit_reference_bounded_noise_plus_model_error_interval_box | `artifacts/logs/certified_od.log` |
| Certified OD contraction factor | 0.621928351028 | `artifacts/logs/certified_od.log` |
| Certified OD box radius position km | 2.450042314415 | `artifacts/logs/certified_od.log` |
| Certified OD box radius velocity km/s | 0.023644975595 | `artifacts/logs/certified_od.log` |
| Certified OD model error applied | 1 | `artifacts/logs/certified_od.log` |
| Certified OD exact backend | 120bit_dyadic_outward | `artifacts/logs/certified_od.log` |
| Certified OD exact h contained in f64 box | 1 | `artifacts/logs/certified_od.log` |
| Certified OD station coords exact | 1 | `artifacts/logs/certified_od.log` |
| Certified OD station source decimal strings | 1 | `artifacts/logs/certified_od.log` |
| Certified OD station containment negative | 1 | `artifacts/logs/certified_od.log` |
| Certified OD exact contraction upper | 6.2192835102484519e-1 | `artifacts/logs/certified_od.log` |
| Certified OD exact Krawczyk inclusion | 1 | `artifacts/logs/certified_od.log` |
| Certified OD exact left-inverse residual upper | 4.3466165227646080e-27 | `artifacts/logs/certified_od.log` |
| Certified OD out-of-sigma rejected | 1 | `artifacts/logs/certified_od.log` |
| Recorded SLR OD data SHA-256 | f346bd7e5ba2bd187feee7dcf3300f19f67a6c278a0a4bd1a5543bf859547e3d | `artifacts/logs/recorded_od.log` |
| Recorded SLR OD station coords exact | 1 | `artifacts/logs/recorded_od.log` |
| Recorded SLR OD station source decimal strings | 1 | `artifacts/logs/recorded_od.log` |
| Recorded SLR OD station containment negative | 1 | `artifacts/logs/recorded_od.log` |
| Recorded SLR OD observations | real_recorded_slr_normal_points_not_radar | `artifacts/logs/recorded_od.log` |
| Recorded SLR OD fit RMS km | 0.000560223 | `artifacts/logs/recorded_od.log` |
| Recorded SLR OD fit max abs km | 0.001687097 | `artifacts/logs/recorded_od.log` |
| Recorded SLR OD Krawczyk contraction | 0.857797831130 | `artifacts/logs/recorded_od.log` |
| Recorded SLR OD Krawczyk inclusion | 1 | `artifacts/logs/recorded_od.log` |
| Recorded SLR OD scope | recorded_slr_ranges_not_radar;short_pass_range_only_two_body_j2_not_full_force;station_coords_decimal_exact | `artifacts/logs/recorded_od.log` |
| Recorded radar data SHA-256 | b8e0b55f678a3e8b10fa7f451b1de216b1864dbba82a24248df8dd9025f029ba | `artifacts/logs/recorded_radar.log` |
| Recorded radar source talk / paper SHA-256 | 84ca1fed4b415a8caf9e72ff1ca2f26723fc4b44aefc1998b211263071327d8a / 83ae342c249baf89edc7d3aacb04d56f5fd968911dabd939ba0c265508b14d89 | `artifacts/logs/recorded_radar.log` |
| Recorded radar satellite / NORAD / station | PROBA-1 / 26958 / EISCAT_TROMSO_UHF | `artifacts/logs/recorded_radar.log` |
| Recorded radar observations / observables | 4 / 16 | `artifacts/logs/recorded_radar.log` |
| Recorded radar fit RMS range m | 2.678951 | `artifacts/logs/recorded_radar.log` |
| Recorded radar fit max range m | 4.652331 | `artifacts/logs/recorded_radar.log` |
| Recorded radar fit RMS range-rate m/s | 0.157605 | `artifacts/logs/recorded_radar.log` |
| Recorded radar obs within declared box | 1 | `artifacts/logs/recorded_radar.log` |
| Recorded radar scope | recorded_eiscat_uhf_radar_range_rangerate_az_el_fit;two_body_j2;interval_krawczyk_on_recorded_central_values;residual_box_checked_separately | `artifacts/logs/recorded_radar.log` |
| Recorded radar Krawczyk inclusion | 1 | `artifacts/logs/recorded_radar.log` |
| Recorded radar Krawczyk contraction | 0.574298780359 | `artifacts/logs/recorded_radar.log` |
| Recorded radar Krawczyk observable mode | recorded_central_values | `artifacts/logs/recorded_radar.log` |
| Recorded radar Krawczyk scope | interval_krawczyk_certified_recorded_point_observables_with_declared_sigma_box_residual_checked_separately | `artifacts/logs/recorded_radar.log` |
| Recorded SLR multi-orbit satellite / observations | LAGEOS-1 / 179 | `artifacts/logs/recorded_slr_full.log` |
| Recorded SLR multi-orbit stations / pass segments / arc hours | 8 / 30 / 38.218 | `artifacts/logs/recorded_slr_full.log` |
| Recorded SLR multi-orbit fit RMS / max km | 0.037008931 / 0.107447742 | `artifacts/logs/recorded_slr_full.log` |
| Recorded SLR multi-orbit shooting segments / unknowns / equations | 236 / 1416 / 1416 | `artifacts/logs/recorded_slr_full.log` |
| Recorded SLR multi-orbit max shooting segment s | 1800.0 | `artifacts/logs/recorded_slr_full.log` |
| Recorded SLR multi-orbit Krawczyk projected normal equations | 1 | `artifacts/logs/recorded_slr_full.log` |
| Recorded SLR multi-orbit Krawczyk contraction | 0.000156723778 | `artifacts/logs/recorded_slr_full.log` |
| Recorded SLR multi-orbit Krawczyk full arc | 1 | `artifacts/logs/recorded_slr_full.log` |
| Recorded SLR multi-orbit Krawczyk center / max scaled | 0.325092615961 / 0.325214827675 | `artifacts/logs/recorded_slr_full.log` |
| Recorded SLR multi-orbit scope | real_recorded_slr_ranges_not_radar;multi_orbit_38h_multi_station_range_only;force_two_body_j2_sun_moon_srp_not_full_egm96_no_drag;full_arc_multiple_shooting_projected_normal_equation_interval_krawczyk_certified | `artifacts/logs/recorded_slr_full.log` |
| Certified OD tampered observations disjoint | 1 | `artifacts/logs/certified_od.log` |
| Certified FMM model | interval_octree_m2l_local_expansion_degree2_rigorous_remainder | `artifacts/logs/certified_fmm.log` |
| Certified FMM rigorous error upper | 2.416375828e-3 | `artifacts/logs/certified_fmm.log` |
| Certified FMM direct sample error upper | 1.488548031e-5 | `artifacts/logs/certified_fmm.log` |
| Certified FMM exact dyadic backend | exact_120bit_dyadic_interval | `artifacts/logs/certified_fmm.log` |
| Certified FMM exact dyadic targets | 544 | `artifacts/logs/certified_fmm.log` |
| Certified FMM exact all targets | 1 | `artifacts/logs/certified_fmm.log` |
| Certified FMM exact targets moderate / 50k | 512 / 32 | `artifacts/logs/certified_fmm.log` |
| Certified FMM tight bound rejected | 1 | `artifacts/logs/certified_fmm.log` |
| Kessler model | validated_master8_nonlinear_quadratic_fragmentation_calibrated_per_shell_cross_sections | `artifacts/logs/kessler_equilibrium.log` |
| Kessler nonlinear model | quadratic_shell_fragmentation_monotone_interval_endpoint | `artifacts/logs/kessler_equilibrium.log` |
| Kessler nonlinear collision terms | quadratic_population_n_squared | `artifacts/logs/kessler_equilibrium.log` |
| Kessler nonlinear collapse year lower / upper | 1 / 3 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler nonlinear growth certified | 1 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler linear model | tangent_jacobian_of_nonlinear_shell_map_at_initial_population | `artifacts/logs/kessler_equilibrium.log` |
| Kessler linear model scope | true_tangent_jacobian_at_n0 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler spectral radius lower / upper | 7.216057926218 / 19.963038511042 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler growth certified | 1 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler collapse year lower / upper | 1 / 3 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler calibrated yield interval | 1993 3000 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler calibrated spectral radius lower / upper | 7.216057926218 / 19.963038511042 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler calibrated collapse year lower / upper | 1 / 3 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler interval-power collapse year lower / upper | 1 / 3 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler exact dyadic backend | 1 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler exact Collatz cross-check | 1 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler size model scope | gcat_projected_area_equivalent_diameter_per_dimension_flags_plus_nasa_sem_rcs_per_shell | `artifacts/logs/kessler_equilibrium.log` |
| Kessler GCAT payload median equivalent diameter m | 9.046167 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler NASA SEM debris equivalent-diameter quantiles m | 0.080879 0.108931 0.130270 0.154881 0.303936 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler missing-RCS debris shell-local / global | 73 / 0 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler per-shell collision cross-section min / max m2 | 0.005594958030 272.529462847370 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler calibrated yield interval | 1993 3000 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler yield lower source | observed_max_tracked_breakup_survivors | `artifacts/logs/kessler_equilibrium.log` |
| Kessler yield upper source | declared_cap_3000 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler legacy declared-envelope rho lower / upper | 1.000805728572 / 1.043923378871 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler legacy declared-envelope collapse year lower / upper | 74 / 3796 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler GCAT invalid fixtures rejected | 7 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler SEM invalid fixtures rejected | 6 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler RCS coverage objects | 2968 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler RCS debris d_eq quantiles m | 0.071365 0.108817 0.130131 0.154716 0.303616 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler RCS HBD scenario m | 0.114856681 0.174560731 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler RCS scenario rho lower / upper | 1.002120826088 / 1.008365056201 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler RCS scenario collapse year lower / upper | 386 / 1444 | `artifacts/logs/kessler_equilibrium.log` |
| Kessler RCS scenario scope | rcs_equivalent_area_diameter_debris_pair_half_iqr_global_sensitivity | `artifacts/logs/kessler_equilibrium.log` |
| Kessler perturbed straddle rejected | 1 | `artifacts/logs/kessler_equilibrium.log` |
| Certified avoidance model | interval_branch_and_bound_nonlinear_j2 | `artifacts/logs/certified_avoidance.log` |
| Certified avoidance dynamics | 3d_nonlinear_two_body_j2_interval_rk4_eccentric | `artifacts/logs/certified_avoidance.log` |
| Certified avoidance J2 term | enabled | `artifacts/logs/certified_avoidance.log` |
| Certified avoidance out-of-plane state | 1 | `artifacts/logs/certified_avoidance.log` |
| Certified avoidance plan dv norm m/s | 29.394 | `artifacts/logs/certified_avoidance.log` |
| Certified avoidance minimum clearance m | 1524.041 | `artifacts/logs/certified_avoidance.log` |
| Certified avoidance uncertainty box certified | 1 | `artifacts/logs/certified_avoidance.log` |
| Certified avoidance nominal-only rejected | 1 | `artifacts/logs/certified_avoidance.log` |
| Certified avoidance exact backend | 120bit_dyadic_nonlinear_j2_rk4_squared_distance | `artifacts/logs/certified_avoidance.log` |
| Certified avoidance exact dyadic cross-check | 1 | `artifacts/logs/certified_avoidance.log` |
| Certified P_c screen model | declared_isotropic_tle_epoch_encounter_covariance | `artifacts/logs/certified_pc_screen.log` |
| Certified P_c screen method | outward_interval_foster_estes_disk_integral_bounds | `artifacts/logs/certified_pc_screen.log` |
| Certified P_c screen scope | declared_covariance_and_hbr_not_fitted_cdm; positions_are_catalog_epoch_kepler_f64_point_inputs | `artifacts/logs/certified_pc_screen.log` |
| Certified P_c screen catalog objects | 14577 | `artifacts/logs/certified_pc_screen.log` |
| Certified P_c screen close pairs | 23234 | `artifacts/logs/certified_pc_screen.log` |
| Certified P_c screen total P_c lower / upper ppm | 665.026277642 / 666.336485203 | `artifacts/logs/certified_pc_screen.log` |
| Certified P_c screen top-k | 16 | `artifacts/logs/certified_pc_screen.log` |
| Certified P_c screen top-k separated | 1 | `artifacts/logs/certified_pc_screen.log` |
| Certified P_c screen invalid covariance rejected | 1 | `artifacts/logs/certified_pc_screen.log` |
| Certified P_c screen NaN distance rejected | 1 | `artifacts/logs/certified_pc_screen.log` |
| Full-catalog objects | 14577 | `artifacts/logs/catalog_shards.log` |
| Full-catalog shards | 8 | `artifacts/logs/catalog_shards.log` |
| Full-catalog shard records | 15025 | `artifacts/logs/catalog_shards.log` |
| Full-catalog reversible roundtrip max delta | 0 | `artifacts/logs/catalog_shards.log` |
| Full-catalog threshold attestation scheme | shamir_5_of_8_over_2^61-1 | `artifacts/logs/catalog_shards.log` |
| Full-catalog Byzantine tamper culprit | 3 | `artifacts/logs/catalog_shards.log` |
| Full-catalog Byzantine drop shard | 5 | `artifacts/logs/catalog_shards.log` |
| Full-catalog result | ok | `artifacts/logs/catalog_shards.log` |
| J2+drag fields | 36 | `artifacts/logs/orbit_j2_drag_run.log` |
| J2+drag burn dV | 525 | `artifacts/logs/orbit_j2_drag_run.log` |
| J2+drag burn rewind max delta | 0 | `artifacts/logs/orbit_j2_drag_run.log` |
| J2+drag long horizon ticks | 4096 | `artifacts/logs/orbit_j2_drag_run.log` |
| J2+drag long rewind max delta | 0 | `artifacts/logs/orbit_j2_drag_run.log` |
| J2+drag stored snapshots | 0 | `artifacts/logs/orbit_j2_drag_run.log` |
| J2+drag result | ok | `artifacts/logs/orbit_j2_drag_run.log` |
| J2 gate model | full_width_signed_two_complement_reversible_netlist | `artifacts/logs/orbit_j2_drag_gate_export.log` |
| J2 gate width | 64 | `artifacts/logs/orbit_j2_drag_gate_export.log` |
| J2 gate count | 3492171 | `artifacts/logs/orbit_j2_drag_gate_export.log` |
| J2 gate wires | 632953 | `artifacts/logs/orbit_j2_drag_gate_export.log` |
| J2 gate parity vectors | 8 | `artifacts/logs/orbit_j2_drag_gate_export.log` |
| J2 gate compiler model | coyote_apple_rev_emit_general_64bit_mul_div | `artifacts/logs/orbit_j2_drag_gate_export.log` |
| J2 gate compiler gates / wires / ancillas | 3492171 / 632953 / 630649 | `artifacts/logs/orbit_j2_drag_gate_export.log` |
| J2 gate compiler Toffoli / CNOT / NOT | 1739446 / 1450501 / 302224 | `artifacts/logs/orbit_j2_drag_gate_export.log` |
| J2 gate compiler verified roundtrips | 128 | `artifacts/logs/orbit_j2_drag_gate_export.log` |
| J2 gate compiler adiabatic cert / verilog parity / oracle parity / result | pass / 1 / 1 / ok | `artifacts/logs/orbit_j2_drag_gate_export.log` |
| Orbit fields | 21 | `artifacts/logs/orbit_run.log` |
| Orbit energy drift | 0 | `artifacts/logs/orbit_run.log` |
| Orbit momentum delta | 0 | `artifacts/logs/orbit_run.log` |
| Orbit angular momentum delta | 0 | `artifacts/logs/orbit_run.log` |
| Orbit rewind max delta | 0 | `artifacts/logs/orbit_run.log` |
| Debris fields | 36 | `artifacts/logs/debris_run.log` |
| Debris collision avoided | true | `artifacts/logs/debris_run.log` |
| Debris stored snapshots | 0 | `artifacts/logs/debris_run.log` |
| Debris rewind max delta | 0 | `artifacts/logs/debris_run.log` |
| Revtrain fields | 24 | `artifacts/logs/rtrain_run.log` |
| Revtrain unlearn max delta | 0 | `artifacts/logs/rtrain_run.log` |
| Encrypted conjunction fields | 31 | `artifacts/logs/enc_conjunction_run.log` |
| Encrypted conjunction full Foster-Estes ppm | 26241.35670466383 | `artifacts/logs/enc_conjunction_run.log` |
| Encrypted conjunction wrong-key collisions | 0 | `artifacts/logs/enc_conjunction_run.log` |
| Mesh objects | 1024 | `artifacts/logs/constellation_run.log` |
| Mesh shards | 2 | `artifacts/logs/constellation_run.log` |
| Mesh seam state max delta | 0 | `artifacts/logs/constellation_run.log` |
| Malicious screen result | ok | `artifacts/logs/malicious_screen.log` |
| Hifi model | egm96_36x36_drag_srp_sun_moon_rk4 | `artifacts/logs/op_hifi.log` |
| Hifi frame model | eme2000_to_itrf_iau1976_precession_iau1980_nutation_gast | `artifacts/logs/op_hifi.log` |
| Hifi NRLMSISE-00 density at 400 km | msis_density_400km_kg_m3 2.595232e-12 | `artifacts/logs/op_hifi.log` |
| Orekit 24 h RMS drag off km | 2.507460 | `artifacts/logs/op_hifi.log` |
| Orekit 24 h RMS simple exponential drag km | 2.507473 | `artifacts/logs/op_hifi.log` |
| Orekit 24 h RMS NRLMSISE-00 drag km | 5.046825 | `artifacts/logs/op_hifi.log` |
| NASA CARA recomputed full Foster-Estes P_c ppm | 162.214 | `artifacts/logs/op_hifi.log` |
| NASA CARA CDM parsed self-consistency P_c ppm | 160.123 | `artifacts/logs/op_hifi.log` |
| NASA CARA published P_c ppm | 160.100 | `artifacts/logs/op_hifi.log` |
| FMM validation relative RMS (4096) | 0.000039 | `artifacts/logs/op_fmm.log` |
| FMM 50,000-object speedup | 13.36 | `artifacts/logs/op_fmm.log` |
| MASTER-8 reference shell flux per m2 year | 4.319465e-5 | `artifacts/logs/op_crash.log` |
| CRASH clock years per satellite | 2315.101 | `artifacts/logs/op_crash.log` |
| CRASH clock constellation years | 0.231510 | `artifacts/logs/op_crash.log` |
| ANE orbit arm latency min / p50 / p95 / p99 / max us | 67.625 / 88.250 / 126.417 / 132.750 / 154.958 | `artifacts/ane/bench_orbit.log` |
| ANE orbit arm target p99 us / pass | 150.000 / 1 | `artifacts/ane/bench_orbit.log` |
| ANE constellation arm latency min / p50 / p95 / p99 / max us | 67.875 / 87.083 / 126.250 / 133.125 / 157.833 | `artifacts/ane/bench_constellation.log` |
| ANE constellation arm target p99 us / pass | 250.000 / 1 | `artifacts/ane/bench_constellation.log` |
| ANE nonlinear J2 plane model | nonlinear_fp16_mil_elementwise_quadrupole | `artifacts/logs/ane_j2_plane.log` |
| ANE nonlinear J2 plane execution | e5rt | `artifacts/logs/ane_j2_plane.log` |
| ANE nonlinear J2 plane lanes / Newton iterations | 32 / 3 | `artifacts/logs/ane_j2_plane.log` |
| ANE nonlinear J2 plane parity / max abs err / max rel err | 1 / 1.175100162e-6 / 2.252604830e-3 | `artifacts/logs/ane_j2_plane.log` |
<!-- RECEIPTS:END README_RECEIPTS -->

### Kernel, gate and parity summary

| Kernel / function | Rev pairs | Gates | Parity fields | Single-tick ANE latency |
| --- | ---: | ---: | ---: | ---: |
| `orbit_symplectic` `step` | 6 | 29,214 | 21 | 68.292 µs |
| `debris_rewind` `step` (+ `secondary_breakup`) | 5 | 61,857 | 36 | 43.167 µs |
| `orbit_revtrain` `orbit_revtrain_step` | 4 | 43,341 | 24 | 46.167 µs |
| `enc_conjunction` `conjunction_eval` | 2 | 34,060 | 31 | 45.667 µs |
| `enc_conjunction` `ephemeris_release` | 2 | 18,068 | — | — |
| `multiparty_screen` `multiparty_screen` | 1 | 9,729 | 13 (enc_rev) | — |
| `constellation_mesh` `shard_a_step` (+ `multipole_open`) | 3 | 556,224 | 256 packed (512 objects) | 46.166 µs |
| `constellation_mesh` `shard_b_step` | 3 | 556,224 | 256 packed (512 objects) | 46.125 µs |
| `orbit_j2_drag` full 64-bit gate plane | 2 | 3,492,171 | 288 outputs (8 vectors) | — |

All affine kernels: `revcheck max|Δ| 0.000000`, `rev_emit garbage_bits_max 0`, `landauer_floor_joules 0.0`, structural Verilog `assign_per_gate=1`, zero behavioral constructs, three-plane parity exact. `multiparty_screen` passes `revcheck max|Δ| 0` and `enc_rev` (9,729 gates, wrong-key collisions 0). `orbit_j2_drag` passes `revcheck` (2 pairs, `max|Δ| 0`) and CPU `uncall` rewind; its full signed-64-bit gate plane from the general 64-bit `rev_emit` lowering (3,492,171 gates, 632,953 wires, 630,649 ancillas, garbage 0, Landauer 0.0, adiabatic cert pass, Verilog-vs-VM and oracle parity on 288 outputs across 8 vectors, 128 verified roundtrips) is exact for wrapping inputs with nonzero computed denominators and no `INT64_MIN / -1`; the nonlinear fp16 ANE J2 quadrupole plane runs on `e5rt` (32 lanes, elementwise squares, conv reductions, 3 Newton inverse-square-root iterations; 5 vectors / 15 components match CPU fp64 to max abs error `1.175100162e-6`, max rel error `2.252604830e-3`, HWX emitted, `make prove_ane_j2`), approximate fp16 and separate from the exact 64-bit gate plane.

### 10,000-tick wired-IOSurface ANE benchmark

Cold precompiled `.hwx` load, direct `e5rt` evaluation, real-time thread policy, 10,000 consecutive feedback ticks:

| Run | Cold `.hwx` load | min | p50 | p95 | p99 | max | Gate |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Base 3D orbit step (21 lanes) | 6,187.208 µs | 73.209 µs | 89.125 µs | 102.667 µs | 121.500 µs | 135.916 µs | `< 150 µs` p99 |
| 1,024-object constellation shard (256 packed lanes) | 6,151.750 µs | 71.708 µs | 89.334 µs | 123.541 µs | 137.500 µs | 149.083 µs | `< 250 µs` |

### Physics and capability receipts

```text
ORBIT:   fields 21, bodies 2, dimensions 3, symplectic_split kick_drift,
         kepler_split 1, kepler_drift 1, gravity_kick 1, encounter_switch 1,
         invariant_energy discrete_quadratic, energy_initial 614,
         energy_step_delta 0, energy_final 614, energy_drift 0,
         momentum_initial 3, momentum_final 3, momentum_delta 0,
         angular_momentum_initial 47, angular_momentum_final 47,
         angular_momentum_delta 0, kinetic_initial 7, closest_approach_d2 282,
         closest_approach_tick 2, switch_kinetic_delta 0, switch_momentum_delta 0,
         thruster_burn 1, delta_v_burn 4, burn_ax 2, burn_ay -1, burn_az 1,
         burns_applied 1, conjunction_checks 10, stored_snapshots 0,
         rewind_max_delta 0, recovered 1, uncall_rewind 1

DEBRIS:  fields 24, kessler_fragments 2, kessler_constellation_sats 1,
         symplectic_split kick_drift, conjunction_predicted true,
         screening_horizon_ticks 24, predicted_tca_tick 24,
         closest_approach_tick 1, miss2_tca_no_burn 9, miss_distance_no_burn 3,
         miss2_tca_with_burn 107, miss_distance_after_burn 10,
         min_miss2_no_burn 3, avoidance_burn 1, burn_tick 13,
         delta_v_burn 12, burn_dvx 5, burn_dvy 5, burn_dvz -2,
         collision_avoided true, fragment_separation_min2 0, breakup_epoch 0,
         breakup_origin_x 7, breakup_origin_y -5, breakup_origin_z 3,
         root_cause_event debris_breakup, root_cause_identified true,
         stored_snapshots 0, rewind_max_delta 0, recovered 1, uncall_rewind 1

REVTRAIN: fields 24, drag_j2_cells 8, orbit_revtrain_prior none_blind_start,
         adjoint_cost_initial 180, adjoint_cost_final 12,
         cycle_skips_initial 4, cycle_skips_final 0, cycleskip_immune true,
         salc_sources 4, salc_crosstalk_db -42, salc_log_cosh 1,
         crosstalk_suppressed 1, tikhonov_lambda 8, tv_weight_adaptive 1,
         reg_norm_final 192, edge_sharpening blocky_tv,
         edge_sharpness_initial 2, edge_sharpness_final 26,
         drag_density_fit 1, j2_zonal_harmonic_fit 1,
         radar_tle_observations 64, revtrain_steps 24,
         constant_state_bytes 4194304, constant_memory_1,
         drag_birth_cd 22, j2_birth_coeff 18, p_final_0 22, p_final_4 20,
         unlearn_steps 24, unlearn_max_delta 0, birth_orbit_params_restored 1,
         unlearned_p_0 22, rewind_max_delta 0, recovered 1, uncall_rewind 1,
         4 MiB constant live state loaded on wired e5rt graph (orbit_graph_identity_ok 1)

ENC:     fields 16, functions conjunction_eval + ephemeris_release,
         domains competing_satellite_operators,defense_constellations,
         operator_a_label 60, operator_b_label 14, miss_distance 21, tca 9,
         collision_probability 4, screened 156405, blind_operator_stability 1,
         enc_rev faithful=true inverse_labels=true wrong-key collisions=0
         (conjunction_eval 34,060 gates / 371,584 probes; ephemeris_release 18,068 gates / 200,252 probes),
         DP randomized_response ε=0.5, 3 releases, composed ε=1.500000 δ=0.000e0
         within budget ε=2/δ=1e-9; over-budget ε=1 fails closed (rc=1),
         rewind_max_delta 0

MESH:    mesh_objects 1024, constellation_shards 2, shard_a_objects 512,
         shard_b_objects 512, shard_a_packed_lanes 256, shard_b_packed_lanes 256,
         objects_per_lane 2, boundary_seam_lanes 32, boundary_seam_objects 64,
         seam_state_max_delta 0, boundary_continuity true,
         witness_protocol mutual_sha256, witness_objects 1024, seam_pairs 64,
         mutual_witness 1, mutual_witness_verified 1, single_bit_tamper_detected 1,
         SHA-256 shard/transcript/attestation digests verified, rewind_max_delta 0

UDP:     fixed ring frame_len 148, ring_cap 64, token 0x4F524252,
         radar_array space_surveillance, radar_frames_sent 78,
         radar_frames_accepted 72, ring_evicted 8,
         crc/token/replay/short/bounds/header rejected 1 each,
         feedback_ticks 8, rollback_bit_exact 1

Demo:    demo/orbit_rev_showcase.mp4, 1920x1080 H.264 high profile CRF 16, 30 fps, 30 s,
         900 frames; four 7.5 s scenes: 3D Earth/LEO orbital shell with Kessler debris,
         blind encrypted conjunction screening with DP budget, ANE thruster avoidance burn,
         exact reverse-time rewind tracing debris back to origin with MAX DELTA = 0.000000

Demo HQ: demo/orbit_rev_showcase_4k60.mp4, 3840x2160 H.264 High CRF 15, 60 fps, 40 s,
         2400 frames, 9 render threads, 96.6 s end-to-end; AAC LC 48 kHz stereo 256 kbps
         procedural soundtrack (mean -18.7 dB, max -1.4 dB); 36 MiB;
         six chapters: INTRO, ORBITAL SHELL, BLIND SCREENING, AVOIDANCE BURN,
         EXACT REWIND, OUTRO; CoreText Avenir Next + Menlo typography, antialiased
         primitives, HQ Earth shader, exact integer rewind trajectory, MAX|DELTA| = 0.000000
```

## Hardening and frontier extensions (measured)

### A1. Fixed-point astrodynamic scaling and quantization bounds

Lattice constants in `src/orbit_symplectic.cy` and `tools/gen_orbit.rs`:

| Quantity | Lattice unit | Rounding span | Derived bound |
| --- | ---: | ---: | ---: |
| Position | 1 unit = 2 mm (`2 mm`) | ±1 mm | — |
| Velocity | 1 unit = 0.02 m/s (`20 mm/s`) | ±0.01 m/s (`±10 mm/s`) | semi-major axis ≤ 2 ppm; period ≤ 3 ppm relative |
| Tick `dt` | 0.1 s | — | exact integer map; 2 mm / 0.1 s = 20 mm/s |

The discrete quadratic energy is conserved exactly for every state, so quantization error does not accumulate: `make prove_quantization_bounds` runs 64-tick LEO circular, eccentric LEO and MEO regimes and reports `quant_leo_energy_drift 0`, `quant_ecc_energy_drift 0`, `quant_meo_energy_drift 0`, `quant_lattice_peak 4240 < 268435456 (2^28)`, `quant_lattice_overflow 0`, `quant_secular_drift_64_ticks 0`.

### A2. Asymptotic N-body scaling and cell-list screening

- Central-body Kepler drift + J2: `O(N)` = 1,024 ops.
- Spatial shell/lane neighbor screening bounded by the 64-object seam: `O(N·k)` with `k = 64` = 65,536 ops.
- Total `screening_complexity_ops 66560` vs `naive_all_pairs_ops 1047552` (1,024·1,023), a 15× reduction and strictly sub-quadratic token count (`screening_subquadratic 1`).
- These are analytical operation-count estimates for the documented screening model. The reversible mesh kernel itself runs 320 lattice ops per shard tick (128 base shear ops + 192 cell-opening transfer ops); the screening receipts do not claim to be executed instruction counts.

### A3. Standalone audit bundle

`make audit_bundle` writes `artifacts/audit/` (251 files, ~1.1 GB) with generated `.cy` sources, `.vec` vectors, structural netlists `*.net.json`, adiabatic cost `*.adi.json`, emitted structural Verilog `*.v` (one `assign` per gate), Landauer certificates, proof/ANE logs, expected simulator outputs, bundled tool sources, GCAT/SEM/EISCAT/LAGEOS data and `SHA256SUMS.txt`. `make verify_audit` needs only standard Rust/Unix tools (no `coyote-apple`, no `mil_infer`, no ANE): it checks the SHA-256 manifest, rebuilds `tools/verilog_export`, re-runs `cert` and `sim` for all six affine netlists, checks the bundled `multiparty_screen` receipts offline, rebuilds and runs the eleven bundled certified/protocol tools (`certified_od`, `certified_fe`, `certified_fmm`, `kessler_equilibrium`, `certified_avoidance`, `malicious_screen`, `catalog_shards`, `certified_pc_screen`, `recorded_od`, `recorded_radar`, `recorded_slr_full`), and passes `PASS verify_audit`. The bundle includes the large compiler-emitted J2 gate netlist and Verilog (~465 MB).

### B1. Encrypted Foster-Estes / Alfano collision probability with garbled B-plane projection

`enc_conjunction` carries 31 encrypted fields. The garbled reversible `conjunction_eval` step updates the encrypted B-plane states and accumulates the full 2x2 encounter-plane covariance across the 8 eval ticks (`cov_acc_xx 200`, `cov_acc_yy 128`, `cov_acc_xy -24`) together with `proj_var 376`, `bpx 8`, `bpy -12`. The kernel now evaluates the **full 2D Foster–Estes disk integral** over the full covariance and combined hard-body radius 4 in `.cy` host code (`pc_full_fe`, deterministic 40x80 polar quadrature with f64): measured `enc_pc_full_foster_estes_ppm 26241.357`, matching the independent Rust reference `fe_pc_synthetic_ppm 26241.282` and Monte Carlo `26152.3 ± 89 ppm` (`fe_pc_mc_delta_ppm 88.949`). The older scalar Padé [2/2] post-check is retained as a comparison (`enc_pc_fixed_ppm 758363`, absolute error ≤600 ppm on x ≤1) and is clearly labelled as not a disk integral. The probability evaluation remains a host post-process on garbled outputs because reversible gates are linear; the encrypted inputs and covariance accumulation are inside the garbled circuit. `enc_pc_wrong_key_collisions 0`; `conjunction_eval` 34,060 gates / 31 fields; `enc_rev` raises `gates=[34060 18068]`, `wrong-key collisions=0`; ANE parity 45.667 µs.

Real-data validation: `tools/hifi_orbit` evaluates full 2D Foster–Estes on the public NASA CARA ICON conjunction (NASA/SP-20205011318 Rev 2 Vol 2, Appendix N, HBR 4.5 m, published Pc 1.601e-4): measured `fe_pc_nasa_cdm_ppm 162.214` vs published `160.100` ppm (1.32% difference, using the EME2000→ITRF IAU-1976 precession + IAU-1980 nutation + GAST frame model; the Appendix covariance is rounded). The CDM-parsed self-consistency check remains `160.123 ppm`.

### B2. Reversible CRASH-Clock cascade and secondary breakup

`debris_rewind` adds 36 fields, a reversible `secondary_breakup` XOR spawn and a 48-tick deterministic cascade. What the kernel actually computes: it propagates 5 objects (satellite, fragments A/B, secondary fragments P/Q) and each tick evaluates all 10 pairwise squared miss distances in lattice units. It counts close-conjunction exposures (pair miss² ≤ 8), records the first post-spawn exposure as collapse, and records the minimum miss² among the 3 primary pairs before spawn. Measured receipts: `crash_clock_metric close_conjunction_exposure_rate`, horizon 48 ticks, threshold miss² 8, 10 pairs, `crash_clock_conjunction_events 40`, mean interval `crash_clock_interval_milliticks 1200` (= 48000/40), `crash_clock_collapse_tick 14` (time s 14, after the reversible spawn at tick 8), `cascade_events 5` (post-spawn exposures), `cascade_spawn_tick 8`, `cascade_spawns 1`, `cascade_fragments 4`, `cascade_primary_trigger_pair_id 3` (sat–A = 1, sat–B = 2, A–B = 3), `cascade_primary_trigger_tick 3`, `cascade_primary_trigger_miss2 0`, `cascade_stored_snapshots 0`, `cascade_rewind_max_delta 0`, `cascade_recovered 1`. This kernel event counter remains a deterministic cascade diagnostic. The physically calibrated debris-flux CRASH clock now lives in `tools/crash_model.rs` and is verified by `make prove_operational` over 14,577 unique real CelesTrak objects and the 72-shell MASTER-8 >10 cm profile: `crash_model calibrated_kinetic_debris_flux_altitude_resolved_master8`, `reference_shell_flux_per_m2_year 4.319465e-5`, `debris_flux_per_m2_year 3.814012e-4`, `crash_clock_years_per_satellite 2315.101`, `crash_clock_constellation_years 0.231510` for 10,000 satellites × 10 m² at 800±50 km, expected 4.319465 collisions/year, Monte Carlo 8×100-year check: 3,573 hits vs 3,455.572 expected. Original single-conjunction receipts stay bit-identical (miss 3→10, dV 12, origin (7,-5,3), max|Δ|=0).

### B3. Reversible multipole-style cell-opening transfer in the constellation mesh

`constellation_mesh` adds a fixed-depth (3-level), branchless, reversible cell-opening transfer stencil (`multipole_open`) inside each of the 8 r-slices of the 256 packed lanes. Each of the 3 levels takes a source row y = 1, 2, 4, adds it to row 0, and subtracts it from mirror row y = 7, 6, 5, so each transfer is zero-sum. This reversible kernel stencil is a conservative linear moment-transfer layer, not a full gravity solver. A real 3D FMM lives in `tools/fmm_catalog.rs` (octree monopole/dipole/quadrupole moments, cell-cell M2L into a quadratic local expansion, downward evaluation, P2P near leaves, theta 0.50, MAC 3.0, leaf max 32): validated against direct O(N²), with measured `fmm_error_rms 0.000039`, `fmm_error_max 0.001201`, 50,000-object run `423.389 ms` vs measured direct `5,593.1 ms` (`13.21×`; timing varies by run), screens 14,577 unique real CelesTrak objects with 23,234 pairs within 50 km, and spatial hash checked against brute force on 2,000 objects. Measured reversible kernel receipts: `multipole_model conservative_cell_opening_stencil`, order 2, depth 3, 32 cells (8 r × 4 j), 256 packed lanes, `multipole_transfer_ops 192` (= 3 levels × 32 cells × 2 ops), `mesh_ops_per_tick 320` (= 128 base shear ops + 192 transfer ops), `multipole_total_momentum_delta 0` on the `multipole_open` step, seam delta 0, 3 rev pairs, `shard_a_step`/`shard_b_step` 556,224 gates each, single-bit tamper still detected, mesh ANE parity 46.2 µs / 46.1 µs, rewind max|Δ|=0.

### C. Certified, malicious-secure and full-catalog extensions (measured)

#### C1. Zero-float certified Foster–Estes probability (`make prove_certified_fe`)

`tools/certified_fe.rs` contains no `f32`/`f64` tokens (the harness greps and fails on either). It parses decimal inputs as exact rationals, evaluates the 2D Gaussian disk integral through an exact polynomial power series and exact disk moments, and encloses `sqrt(det)` and the exponential Taylor remainder with outward-rounded dyadic/rational bounds. Measured receipts: synthetic B-plane case `miss (8,-12)`, covariance `[[200,-24],[-24,128]]`, `hbr 4` gives `certified_fe_synthetic_ppm_lo 26241.281866210` / `hi 26241.281866211` (width `4.8e-11 ppm`); NASA/CARA ICON RTN encounter-plane projection gives `[183.087533623678, 183.087533623679] ppm`. Order-22 convergence overlaps, scale invariance holds, HBR expansion is monotone, and invalid covariance and tamper cases fail closed (`certified_fe_invalid_cov_rejected 1`, `certified_fe_tamper_rejected 1`, `certified_fe_result ok`).

#### C2. Certified interval Krawczyk orbit-determination box (`make prove_certified_od`)

`tools/certified_od.rs` uses outward-rounded interval arithmetic with interval automatic differentiation and a fixed-step RK4 two-body propagator (`dt = 5 s`). The reference truth comes from the offline higher-fidelity ESA Orekit nodrag 6 h state (`data/orekit/orekit_ref.json`, EGM96 36x36, Sun/Moon, SRP), propagated two-body backward to the radar-pass epoch; `data/tle/sgp4_ref.json` is still parsed as a fail-closed check. Observables use real ground-radar geometry: topocentric range, range-rate, and east/north line-of-sight direction cosines (equivalent to azimuth/elevation) from three real sites — Eglin AN/FPS-85 (`30.572394 N, 86.214692 W`), Haystack Observatory (`42.6233 N, 71.4882 W`), and NASA Wallops (`37.9402 N, 75.4664 W`) — with WGS84 station coordinates, GMST Earth rotation, and ECI Earth-rotation station velocity. The pass has 20 station-epoch tracks (80 observables) at 11820/11835/11850/11865/11910/11940/12000/12060 s, all above a 10° elevation mask (minimum `13.347777°`, with `sin(elevation) > sin(10°)` interval-certified over the whole initial box). Measurement boxes are centred on the declared radar geometry with the sensor sigmas (`±0.02 km` range, `±0.001 km/s` range-rate, `±0.001` direction cosine) plus real model-error terms: station position `0.01 km` per axis, station direction `6.667e-5`, UT1 `0.002 s` (`1.458423e-7 rad` rotation), and a step-doubling RK4 truncation term with safety `4×` (`1.157196e-8 km` state, `1.399212e-8` observation). A 6D interval Krawczyk operator with inverse-sigma row scaling and a box-scaled infinity norm certifies `K(X,Y) ⊂ int(X)` for every measurement vector in that box: contraction factor `0.621928351028`, position box radius `2.450008 km`, velocity box radius `0.023645 km/s`, truth-in-box, quantized-state-in-box (`2 mm` position, `1 mm/s` velocity lattice), reference truth image inside the sigma box, and the 10° elevation mask interval-certified over the whole initial box. An independent 120-bit exact-dyadic AD path (`tools/exact_dyadic.rs`) re-evaluates the whole RK4 state and radar observation map over the initial box, the 6×6 Gram inversion and sigma-weighted left inverse C, the Krawczyk operator `K(X,Y)`, and the box-scaled contraction with exact interval endpoints (`certified_od_exact_backend 120bit_dyadic_outward`, `certified_od_exact_scope rk4_state_observation_jacobian_left_inverse_krawczyk_contraction`, `certified_od_exact_contraction_upper 6.2192835102484519e-1`, `certified_od_exact_contraction_lt_one 1`, `certified_od_exact_left_inverse_verified 1`, `certified_od_exact_left_inverse_residual_upper 4.3466165227646080e-27`, `certified_od_exact_left_inverse_c_width_upper 2.8314104216392020e-31`, `certified_od_exact_krawczyk_inclusion 1`, `certified_od_exact_truth_in_box 1`, `certified_od_exact_h_contained_in_f64 1`, `certified_od_exact_truth_image_in_y 1`). Thus for every measurement vector in the declared box there is a unique initial state in `X` with `H(x) = y`, verified by an independent exact path. A 2-sigma range perturbation is rejected (`certified_od_out_of_sigma_rejected 1`) and a tampered 5,000 km range observation is rejected (`certified_od_truth_in_box 1`, `certified_od_inconsistent_rejected 1`, `certified_od_result ok`). Scope: the reference state is the offline Orekit 6 h state, and the box includes the declared station/UT1/RK4 model-error terms; modeled radar geometry is certified here, while recorded laser ranging is certified by `make prove_recorded_od` and recorded radar tracking is fitted by `make prove_recorded_radar`; the residual two-body-vs-full-model discrepancy beyond those terms is not certified. Station nominal WGS84 coordinates are parsed exactly from their decimal source strings into dyadic intervals (`certified_od_station_coords_exact 1`, `certified_od_station_source_decimal_strings 1`, `certified_od_station_containment_negative 1`). `make prove_recorded_od` adds certified OD on real recorded EUROLAS/EDC SLR normal points (GRACE-FO-1, 2026-05-13, 56 one-way ranges from three stations SISL/TKBL/CHAL, pinned file SHA-256 `f346bd7e…`): Gauss-Newton fit RMS `0.000560223 km`, max `0.001687097 km`; declared box `±0.0025 km` range plus station-position `0.001 km` and UT1 `0.002 s` terms; Krawczyk contraction `0.857797831130`, inclusion `1`, observed ranges inside the box, station coordinates parsed exactly from decimal strings (`recorded_od_station_coords_exact 1`). Scope: real recorded laser ranges; short 4.2-minute range-only two-body+J2 pass. Recorded radar is certified by `make prove_recorded_radar` (PROBA-1 EISCAT UHF, 4 epochs / 16 observables, two-body+J2; RMS range `2.678951 m`, range-rate `0.157605 m/s`, all observations inside declared box; interval Krawczyk on recorded central observable values, inclusion `1`, contraction `0.574298780359`, declared sigma box residual checked separately).

#### C3. Certified FMM error bound (`make prove_certified_fmm`)

`tools/certified_fmm.rs` builds a real cell-to-cell degree-2 local-expansion interval FMM: source cells aggregate interval monopole/dipole/quadrupole moments, accepted source cells add a rigorous source-truncation remainder `M * rho^3 * (4 - 3 rho)/(1 - rho)^2 / R^2` plus a rigorous degree-3 local Taylor remainder over the target cell, and near cells use exact interval P2P. It verifies all 512 targets of a moderate LEO cloud and all 32 stratified targets of a 50,000-object LEO shell against exact interval direct summation: `127,255` M2L interactions, max `rho = 0.049659`, rigorous absolute-error upper `2.416375828e-3` (`< 0.01`), relative upper `3.060070207e-3` (`< 0.02`), direct interval max error `1.488548031e-5`, direct intervals contained inside the certified enclosures, and an over-tight claimed bound is rejected (`certified_fmm_bound_holds 1`, `certified_fmm_tight_bound_rejected 1`, `certified_fmm_result ok`). An independent 120-bit exact-dyadic cross-check covers all 544 evaluated targets in parallel threads (`certified_fmm_exact_targets 544`, `certified_fmm_exact_moderate_targets 512`, `certified_fmm_exact_50k_targets 32`, `certified_fmm_exact_all_targets 1`, wall 70.37 s). Scope: the local Taylor term is a conservative box-jet enclosure and dominates the bound; every evaluated target has an exact-dyadic cross-check.

#### C4. Validated Kessler cascade equilibrium (`make prove_kessler_equilibrium`)

`tools/kessler_equilibrium.rs` reads the real 72-point MASTER-8 >10 cm profile, all 14,577 unique real CelesTrak objects, GCAT physical payload dimensions (`data/catalog/gcat_sizes.csv`, 14,577 rows, pinned SHA-256) and the NASA SEM Mie RCS-to-characteristic-length table (`data/catalog/nasa_sem_mie.csv`, pinned SHA-256) for debris. Each payload is modeled as a rectangular box L×D×S with mean isotropic projected area `A = (L*D + L*S + D*S)/2` and hard-body diameter `d_eq = 2*sqrt(A/pi)`, using each dimension's own GCAT ±10% (unflagged) or ±20% (`?`) interval (median `9.046167 m`); each debris object with SATCAT RCS is converted through the NASA SEM over the documented SSN wavelength range (`0.080879 / 0.108931 / 0.130270 / 0.154881 / 0.303936 m` at 5/25/50/75/95% quantiles), with the 73 missing-RCS debris bounded by the measured debris range in their own 25 km shell (all 73 shell-local, 0 global). Per-shell mean pair collision cross-section uses `π/2 (E[d²] + E[d]²)` from those measured distributions (`kessler_sigma_m2_min_max 0.005594958030 272.529462847370`), coupled with the yield interval `[1993, 3000]` (1993 is the observed lower bound, 3000 a declared cap) and interval MASTER-8 per-shell population weights. The main model is a nonlinear quadratic shell-fragmentation map `n_i' = n_i + q_self_i n_i^2 + q_adj_{i-1} n_{i-1}^2 + q_adj_{i+1} n_{i+1}^2`; with yield `[1993, 3000]` it is coordinatewise monotone, so monotone interval endpoint iteration certifies collapse at the declared `10×` initial-population threshold in year bracket `[1, 3]` (`kessler_nonlinear_collapse_year_lo 1`, `kessler_nonlinear_collapse_year_hi 3`). The linear sensitivity is now the true tangent Jacobian of this quadratic map at `n0`: Collatz–Wielandt Perron–Frobenius spectral radius `[7.216057926218, 19.963038511042]` → growth certified (`kessler_growth_certified 1`, `kessler_decay_certified 0`), and collapse year bracket `[1, 3]` (`kessler_collapse_year_lo 1`, `kessler_collapse_year_hi 3`), computed with fixed-endpoint monotone interval powers and verified interval iteration; the principal-block lower bound is exact-dyadic. Real breakup debris snapshots give tracked surviving >10 cm fragment counts: Fengyun-1C `1993`, Cosmos-2251 `581`, Iridium-33 `108`, Cosmos-1408 `2`, so `1993` is the observed yield lower bound. The independent exact-dyadic backend cross-check recomputes Collatz bounds from exact dyadic conversions (`kessler_exact_dyadic_backend 1`, `kessler_exact_collatz_crosscheck 1`). Decay sanity with yield `0` certifies decay; a perturbed operator that straddles 1 is classified `undecided` and rejected. GCAT and SEM parser self-checks reject 7 and 6 malformed/missing fixtures, and malformed GCAT/SEM input files are rejected in `prove_negative_inputs`. Retention: the legacy declared-envelope bracket `[74, 3796]` and SATCAT RCS-equivalent-diameter scenario `[386, 1444]` are kept as tangent-linear sensitivity comparisons (`kessler_rcs_scenario_scope rcs_equivalent_area_diameter_debris_pair_half_iqr_global_sensitivity`); the main model is the GCAT/SEM data-calibrated transport above. Scope: 72-shell nonlinear quadratic fragmentation with box projected-area payload diameters, shell-local missing-RCS bounds, observed lower-bound / declared upper-bound yield, interval MASTER-8 weights and fixed local 0.70/0.15/0.15 coupling; every collision produces the calibrated >10 cm yield and cross-shell collisions and fragment lifetimes are omitted.

#### C5. Nonlinear reversible J2+drag kernel and compiler gate plane (`make prove_orbit_j2_drag`)

`src/orbit_j2_drag.cy` carries 36 fields (nine duplicated coordinate lanes per axis, three velocity, three drag-bath, three burn). It applies nonlinear J2 quadrupole shears with a regularized radius denominator plus drag momentum-exchange shears, then identical drift on every coordinate lane. Measured receipts: `j2dr_j2_shear_initial 5`, `j2dr_bath_64 (14, 5, 4)`, `j2dr_copies_consistent 1`, burn `dV = 525` over 512 ticks rewinds with `max|Δ| 0`, and a 4,096-tick horizon rewinds with `max|Δ| 0`, with `stored_snapshots 0`. `check` and `revcheck` pass (2 pairs, `max|Δ| 0.000000`); `j2dr_result ok`. The full-width gate plane is emitted by the general 64-bit Mul/Div lowering in `coyote-apple` `rev_emit.rs` (no hand-rolled exporter arithmetic): `j2dr_gate_compiler_model coyote_apple_rev_emit_general_64bit_mul_div`, `j2dr_gate_compiler_gates 3492171` (`1,739,446` Toffoli, `1,450,501` CNOT, `302,224` NOT), `632,953` wires, `630,649` clean ancillas, zero garbage, Landauer `0.000e0 J`, `128` verified roundtrips, `j2dr_gate_compiler_verilog_assign_per_gate 1`, `j2dr_gate_compiler_verilog_sim_parity 1`, `j2dr_gate_compiler_oracle_parity 1` on 288 outputs, and `j2dr_gate_compiler_adiabatic_cert pass` (`artifacts/certs/orbit_j2_drag_gate_energy_cert.json`). Scope: exact for all signed 64-bit wrapping inputs with nonzero computed denominators and no `INT64_MIN / -1`. The Apple ANE `mil_infer` path also executes a separate nonlinear fp16 J2 quadrupole plane on `e5rt` (`make prove_ane_j2`): 32 lanes, elementwise squares, conv reductions and 3 Newton inverse-square-root iterations, with 5 test vectors / 15 components matching CPU fp64 to max abs error `1.175100162e-6` and max rel error `2.252604830e-3`, and HWX emitted. It is approximate fp16, distinct from the exact signed-64-bit gate plane. Generated artifacts: ~260 MB gate netlist `.net.json` and ~204 MB structural Verilog `.v`.

#### C6. Box-certified collision-free avoidance plan under declared 3D two-body+J2 dynamics (`make prove_certified_avoidance`)

`tools/certified_avoidance.rs` runs outward-rounded 3D nonlinear interval RK4 propagation (61 ticks, 5 s step, 300 s horizon) of a two-body + J2 model for an eccentric inclined chief (`a = 6900 km`, `e = 0.01`, `cos i = 0.6`), with a 3D relative state, 6D uncertainty box (`x,y,z ±0.300 km`, `vx,vy,vz ±0.0030 km/s`) and interval branch-and-bound over the 3D burn grid (`2 m/s` step, `±20 m/s` x/y, `±8 m/s` z). It finds certified plan `ix=10, iy=10, iz=4` (`dv = (20, 20, 8) m/s`, norm `29.394 m/s`) with nominal clearance `1802.776 m` and certified minimum clearance `1524.041 m >= 1500.000 m`, exploring `3,940` boxes, pruning `237` and checking `1,809` leaves. A nominal-only candidate `ix=4, iy=6, iz=0` clears nominally at `1550.331 m` but is rejected with an unsafe sub-box upper bound `1485.075 m < 1500.000 m` at tick 6; impossible `9999 m` threshold and invalid burn box exit nonzero (`rc=2`). An independent 120-bit exact-dyadic cross-check of the nonlinear J2 RK4 squared distance over the final plan and rejected plan confirms the certified result (`certified_avoidance_exact_dyadic_plan_min_clearance_sq_km2_lo 2.322700000 >= 2.250000000`, `certified_avoidance_exact_dyadic_plan_safe 1`, `certified_avoidance_exact_dyadic_nominal_only_unsafe 1`, `certified_avoidance_exact_dyadic_crosscheck 1`). Scope: nonlinear two-body + J2 in 3D; the linearized CW stage is no longer the certified model.

#### C7. Malicious-secure multi-operator screening (`make prove_malicious_screen`)

`src/multiparty_screen.cy` extends blind screening to three operators (13 encrypted fields, labels 60/14/27, additive shares summing to miss `(6,5)`, miss² `61 <= 64`); `enc_rev` reports `faithful=true inverse_labels=true`, 9,729 gates / 109,752 probes, and zero wrong-key collisions with exact rewind. `tools/malicious_screen.rs` adds pairwise SHA-256 MACs, commitments, cross-recipient consistency, transcript-digest attestation and cryptographically verified abort proofs: 6 authenticated messages pass honestly, wrong-key rejected, active cheater 1 caught via commitment mismatch, equivocation caught with a valid two-MAC conflicting-message abort proof, drop rejected, and transcript tamper rejected (`malicious_result ok`). Scope: the Rust protocol layer models the three-operator authenticated exchange with deterministic test keys and additive shares; the `.cy` `enc_rev` proof certifies the encrypted screening kernel itself.

#### C9. Catalog-wide certified Foster–Estes P_c screen (`make prove_certified_pc_screen`)

`tools/certified_pc_screen.rs` loads and deduplicates the real 14,577-object catalog, screens 23,234 pairs within 50 km, and computes outward-rounded interval Foster–Estes P_c bounds for every pair under a declared isotropic 5 km TLE-epoch covariance and 5 m HBR. It certifies the top-16 threat set by strict separation (`pc_screen_topk_separated 1`), pins pair/top-K SHA-256 digests, and rejects invalid covariance, bad sigma, zero/negative HBR, NaN and inverted intervals. Measured receipts: `pc_screen_pairs 23234`, `pc_screen_total_pc_ppm_lo 665.026277642`, `pc_screen_total_pc_ppm_hi 666.336485203`, top rank `INTELSAT 10-02` / `MEV-2` at `[0.499999750, 0.500000000] ppm`. Scope: bounds certify the declared encounter-plane covariance/HBR model over catalog-epoch Kepler positions treated as exact f64 inputs, not fitted CDM covariance or TLE propagation uncertainty.

#### C8. Reversible full-catalog sharding with Byzantine rollback (`make prove_catalog_shards`)

`tools/catalog_shards.rs` splits all 14,577 real catalog objects across 8 reversible shards with fixed 64-object seam overlaps (`7 × 64`, 15,025 total shard records) and a reversible order-4 integer map per object. It proves reversible roundtrip `max|Δ| 0`, honest seam continuity `0` over 16 ticks, and witnesses for 8 shards. A 5-of-8 Shamir threshold attestation over `2^61-1` reconstructs the transcript secret and public commitment from 5 shares while 4 shares are rejected. Byzantine tamper on shard 3 (seam + internal lane) is detected (`byzantine_tamper_culprit 3`) and canonical replay rollback restores witness and zero seam delta; a dropped shard 5 is detected and recoverable with zero seam delta (`byzantine_catalog_result ok`). Scope: the reversible map is a per-object integer shear proof over real TLE-derived states; recovery replays the deterministic canonical initial state rather than storing state snapshots.

#### C11. Recorded tracking OD on real SLR normal points (`make prove_recorded_od`)

`tools/recorded_od.rs` parses the pinned verbatim EUROLAS/EDC CRD v2 normal point file for GRACE-FO-1 (NORAD 43476, 2026-05-13, SHA-256 `f346bd7e5ba2bd187feee7dcf3300f19f67a6c278a0a4bd1a5543bf859547e3d`) and certifies OD on the real 13:18–13:22 UTC pass detected by three ILRS stations: SISL (4 ranges), TKBL (27), CHAL (25), `56` one-way normal points. A deterministic f64 Gauss-Newton fit under a two-body + J2 interval RK4 model gives fit RMS `0.000560223 km` and max residual `0.001687097 km`. The declared measurement/model-error box is `±0.0025 km` per range plus station-position `0.001 km` per axis and UT1 `0.002 s`; the interval Krawczyk operator certifies inclusion (`recorded_od_krawczyk_inclusion 1`, contraction `0.857797831130`), observed ranges inside the box (`recorded_od_obs_within_sigma_box 1`), state box radii `3 km` / `0.02 km/s`. Station coordinates are parsed from source decimal strings exactly into dyadic intervals (`recorded_od_station_coords_exact 1`, `recorded_od_station_source_decimal_strings 1`, negative containment test `recorded_od_station_containment_negative 1`). Missing and one-byte-tampered files are rejected (SHA-256 mismatch). Scope: real recorded laser ranges, 4.2-minute, 3-station, range-only pass under two-body+J2. Data provenance: `data/observations/README.md`.

#### C12. Recorded EISCAT UHF radar track fit (`make prove_recorded_radar`)

`tools/recorded_radar.rs` parses four real EISCAT Tromsø UHF radar observations of PROBA-1 (NORAD 26958) from 2010-12-01 16:28:40–16:30:02 UTC (82.52 s; `data/observations/eiscat_proba1_20101201.csv`, SHA-256 `b8e0b55f678a3e8b10fa7f451b1de216b1864dbba82a24248df8dd9025f029ba`; source talk and paper PDFs pinned by SHA-256 in `RADAR_README.md`). Each epoch provides range, range-rate, azimuth and elevation (16 observables). The station WGS84 geodetic `69.5847 N, 19.2194 E, 86.28 m` enters the f64 ECEF/ENU geometry directly (the interval Krawczyk propagates the 6 state variables); the fit is deterministic Levenberg–Marquardt f64 under a two-body+J2 interval RK4 model. Measured: fit cost `1.894384717540`, normalized RMS `0.344091622749`, fit RMS range `2.678951 m`, max range `4.652331 m`, RMS range-rate `0.157605 m/s`, and all observations within the declared sigma box (`recorded_radar_obs_within_sigma_box 1`, angle model 0.10°). Missing or tampered observation files are rejected. The outward-rounded interval Krawczyk operator is certified on the recorded central observable values (`recorded_radar_interval_krawczyk_inclusion 1`, `recorded_radar_krawczyk_observable_mode recorded_central_values`, contraction `0.574298780359`). The declared sigma/model-error residual box is checked separately (`recorded_radar_obs_within_sigma_box 1`) rather than folded into the point-observable Krawczyk box. Data provenance: `data/observations/RADAR_README.md`.

#### C13. Multi-orbit recorded SLR fit (`make prove_recorded_slr_full`)

`tools/recorded_slr_full.rs` fits 179 real LAGEOS-1 (NORAD 8820, ILRS 7603901) normal points from 8 ILRS stations over 30 pass segments spanning 137,583.132 s = 38.218 h (multiple 225.3-minute orbits) using two pinned files (`data/observations/lageos1_20261225.np2` SHA-256 `10c25d14…`, `lageos1_20261226.np2` SHA-256 `a85800d0…`). The deterministic f64 Gauss-Newton fit under interval RK4 with two-body + J2 + Sun/Moon third-body + SRP gives RMS `0.037008931 km`, max residual `0.107447742 km`, RMS/sigma `0.246726206`, max/sigma `0.716318279` (measurement sigma 0.150 km), and all observations within the declared sigma box. Missing or tampered files are rejected. The full 38.218 h arc is certified by an interval multiple-shooting Krawczyk proof on the projected normal equations plus continuity constraints: 236 shooting segments with max segment 1800 s, 1416 unknowns and 1416 equations (`recorded_slr_full_multiple_shooting_segments 236`, `recorded_slr_full_krawczyk_projected_normal_equations 1`), scaled center max `0.325092615961`, scaled max abs `0.325214827675`, interval Krawczyk contraction `0.000156723778`, and full-arc inclusion `recorded_slr_full_interval_krawczyk_full_arc 1`. The certificate is for the projected normal-equation square system with continuity constraints, not a raw 179-equation exact-root certificate; the declared 0.150 km sigma box residual check is separate. Data provenance: `data/observations/SLR_FULL_README.md`.

#### C10. Shared exact backend, negative inputs, and generated receipts

- `tools/exact_dyadic.rs` is the shared 120-bit exact signed dyadic interval backend (outward-rounded `parse_decimal`, `sqrt`, `exp`, `ln`, `sin`, `cos`, dual numbers, containment/width helpers) with a self-test `make prove_exact_dyadic` (`exact_dyadic_invalid_rejected 6`). It is used for independent exact cross-checks in `certified_od` (including the RK4/observation Jacobian, left inverse C and Krawczyk contraction), `certified_fmm`, `certified_avoidance`, and `kessler_equilibrium`.
- `make prove_negative_inputs` runs malformed JSON/decimals, NaN and missing-field fixtures (in isolated temp workdirs) against every proof tool and asserts nonzero exit with no false `ok`. Built-in negative controls cover `certified_fe`, `certified_fmm`, `malicious_screen`, `certified_pc_screen`, Kessler RCS/GCAT/SEM parser fixtures, malformed MASTER-8 rows, malformed TLE numeric fields, and malformed SATCAT RCS rows in `crash_model`, `kessler_equilibrium`, and `catalog_shards`. Missing/tampered files are rejected by `recorded_od`, `recorded_radar`, and `recorded_slr_full`.
- `make check_receipts` regenerates the marked receipt blocks in `README.md` and `NASA_EVALUATION.md` from `artifacts/logs/` and `artifacts/ane/`, and fails if a block is missing or stale.

### Validated operational engines

`make prove_operational` builds and runs three pure-Rust tools with measured receipts:

- **High-fidelity propagation (`tools/hifi_orbit.rs`):** Cowell RK4 with EGM96 36x36 fully normalized spherical harmonics, EME2000→ITRF IAU-1976 precession + IAU-1980 nutation + GAST Earth rotation (`hifi_frame_model eme2000_to_itrf_iau1976_precession_iau1980_nutation_gast`), NRLMSISE-00 thermosphere density driven by NOAA/SWPC space weather, co-rotating drag, SRP with cylindrical shadow, and analytic Sun/Moon third-body gravity; independent cross-check against ESA Orekit 12.1.2 over 8 real satellites. Measured 24 h position RMS vs Orekit: `2.507 km` drag off, `2.507 km` simple exponential, `5.047 km` NRLMSISE-00 (the frame model improved NRLMSISE-00 from `5.586 km`; the drag-off residual is `0.37 km` larger). Measured NASA CARA ICON CDM full Foster–Estes `162.214 ppm` vs published `160.100 ppm` (1.32% difference; the CDM self-consistency check gives `160.123 ppm`).
- **Full Foster–Estes P_c:** deterministic quadrature validated against Monte Carlo and against the public NASA CARA ICON CDM; zero-float certified interval enclosure above provides independent outward-rounded bounds.
- **Real FMM + 50k catalog (`tools/fmm_catalog.rs`):** validated against direct O(N²), measured 50,000-object runtimes (423.389 ms FMM vs 5,593.1 ms direct, 13.21×; timing varies by run), screens 14,577 unique real CelesTrak objects with spatial hash checked against brute force.
- **Calibrated debris flux (`tools/crash_model.rs`):** real 14,577-object catalog over 72 altitude shells fitted to ESA MASTER-8 >10 cm profile; 800±50 km reference shell flux `4.319465e-5 m⁻² yr⁻¹`, CRASH clock `2,315.1 years/satellite` (`0.2315 years` for 10,000 satellites × 10 m²), Monte Carlo 8×100-year check `3,573 hits` vs `3,455.57` expected.

Model and certification scope: EGM96 is truncated to degree/order 36 (not full 360×360); NRLMSISE-00 uses the committed NOAA/SWPC space-weather snapshot; Orekit residual is the declared frame/ephemeris difference (measured 24 h RMS `2.507 km` drag off / `5.047 km` NRLMSISE-00 with IAU-1976 precession + IAU-1980 nutation + GAST). Modeled radar OD certifies existence and uniqueness for the declared measurement box under two-body RK4 with exact decimal-parsed station coordinates and an exact-dyadic Jacobian/left-inverse/Krawczyk path; recorded laser ranges are certified by `make prove_recorded_od` (GRACE-FO-1, 56 ranges, 4.2 min, range-only two-body+J2), recorded radar is certified by `make prove_recorded_radar` (PROBA-1 EISCAT UHF, 4 epochs, 16 observables, two-body+J2; interval Krawczyk on recorded central observable values, inclusion `1`, contraction `0.574298780359`, declared sigma box residual checked separately); and multi-orbit LAGEOS-1 SLR is certified by `make prove_recorded_slr_full` (179 points, 8 stations, 38.218 h, two-body+J2+Sun/Moon+SRP; 236 shooting segments / 1416 unknowns projected-normal-equation interval Krawczyk, contraction `0.000156723778`, full-arc inclusion `1`). The Kessler main model is nonlinear quadratic shell fragmentation using GCAT box projected-area payload equivalent diameters, NASA SEM debris RCS equivalent diameters, shell-local missing-RCS bounds, interval MASTER-8 weights and observed-lower/declared-upper yield `[1993, 3000]`, with monotone interval endpoint collapse bracket `[1, 3]` years; its true tangent-Jacobian linear sensitivity gives `rho [7.216057926218, 19.963038511042]`, collapse `[1, 3]` years, with legacy declared-envelope and RCS-equivalent tangent sensitivity brackets retained. Certified FMM is a cell-to-cell degree-2 local-expansion interval FMM whose conservative local Taylor bound dominates the error and whose exact-dyadic cross-check covers all 544 evaluated targets. The nonlinear J2+drag `.cy` kernel is exact at 64-bit VM arithmetic; the compiler-emitted full-width gate plane has 3,492,171 gates, 632,953 wires, 630,649 ancillas, 128 verified roundtrips, adiabatic cert `pass`, and Verilog/oracle parity on 288 outputs across 8 vectors, exact for wrapping inputs with nonzero computed denominators and no `INT64_MIN / -1`; the nonlinear fp16 ANE J2 quadrupole plane runs on `e5rt` (`make prove_ane_j2`: 32 lanes, 5 vectors / 15 components, max abs error `1.175100162e-6`, max rel error `2.252604830e-3`, HWX emitted), approximate fp16 and distinct from the exact 64-bit gate plane. The catalog-wide P_c screen certifies bounds under declared 5 km covariance and 5 m HBR over catalog-epoch Kepler positions, not fitted CDM covariance or TLE propagation uncertainty; nonlinear operational physics, full Foster–Estes and operational FMM run in the native Rust engines.

### Updated demo receipts

`demo/scenes.rs` (1080p30) and `demo/hq/scenes.rs` (4K60) show the measured receipts: quantization scale/drift; garbled B-plane projection with host Padé 2/2 `P_c 758363 PPM` and projected variance 376; CRASH close-conjunction exposure 40 events / collapse tick 14 / trigger pair 3 tick 3; and the 3-level multipole stencil with 192 transfer ops / 320 ops per tick / mesh momentum delta 0.

## Theoretical grounding

1. **Collisional Kepler-splitting symplectic integrator** — `src/orbit_symplectic.cy` combines a central-body Kepler drift (`x += v`, exactly reversible and angular-momentum preserving for central kicks) with pairwise equal-and-opposite integer gravity kicks along the separation vector, folded in a kick-then-drift symmetric split. The integer map has an exact discrete quadratic orbital invariant (Hernandez & Bertschinger, arXiv:1503.02728; Hernandez, arXiv:1902.03684), preserves total linear and angular momentum exactly in integer arithmetic, and gives exact reversal (`revcheck max|Δ| = 0`) with no floating-point secular drift. Phase-space close-encounter switching is an XOR velocity-exchange permutation that conserves kinetic energy and momentum exactly.
2. **Zero-checkpoint collision origin rewind and Kessler cascade forensics** — `src/debris_rewind.cy` propagates a satellite and two breakup fragments forward, predicts a conjunction at the TCA tick, triggers an autonomous avoidance thruster burn (`delta_v_burn`), and then runs the compiler-derived inverse backward in time (`uncall`) with zero saved orbital snapshots (`stored_snapshots 0`). Scanning reversed fragment separation pinpoints the exact breakup origin `(7,-5,3)` at epoch 0 with `rewind_max_delta 0`, following the reversible-computing lineage of Bennett (1973).
3. **On-chip `revtrain` atmospheric-drag and J2 perturbation orbit determination** — `src/orbit_revtrain.cy` updates drag and J2 harmonic model parameters from noisy ground-radar/TLE observations with constant-memory reverse-time adjoint gradients on a 4 MiB constant-state `HWX/e5rt` graph, using SALC log-cosh simultaneous-source encoding, cycle-skip-immune alignment and adaptive Tikhonov + blocky TV regularization, and proves bit-exact `uncall` unlearning back to the birth orbital parameters (`unlearn_max_delta 0`).
4. **Blind multi-operator conjunction screening** — `src/enc_conjunction.cy` lowers pairwise conjunction screening (`miss_distance`, `time_of_closest_approach`, `collision_probability`) through `coyote-apple enc_rev` Yao garbled circuits with zero wrong-key label collisions and a sequential randomized-response differential-privacy budget that fails closed when the declared budget is exceeded.
5. **Constellation mesh witnessing** — `src/constellation_mesh.cy` splits a 1,024-object LEO constellation and debris cloud across two `meshnode` shards with a translation-invariant seam update, SHA-256 boundary continuity witness, mutual attestation transcript and single-bit tamper detection.
6. **Logical reversibility and thermodynamic floor** — every affine kernel compiles to a zero-garbage reversible gate netlist; `rev_emit` and `verilog_export` report `garbage_bits_max 0` and `landauer_floor_joules 0.0` per Landauer (1961) and Bennett (1973). The nonlinear J2+drag kernel is exactly reversible at the 64-bit VM arithmetic level (identity `uncall` with zero snapshots); its full-width signed-64-bit NOT/CNOT/Toffoli gate netlist from the general 64-bit `rev_emit` compiler lowering (3,492,171 gates, 632,953 wires, 630,649 ancillas) has zero garbage, Landauer 0, adiabatic cert `pass`, and Verilog/oracle parity on 288 outputs across 8 vectors, with 128 verified roundtrips; in addition, the nonlinear fp16 ANE J2 quadrupole plane executes on `e5rt` (32 lanes, elementwise squares, conv reductions, 3 Newton inverse-square-root iterations; 5 vectors / 15 components, max abs error `1.175100162e-6`, max rel error `2.252604830e-3`, HWX emitted, `make prove_ane_j2`). The fp16 plane is approximate, not the exact 64-bit gate plane.
7. **Certified interval analysis** — zero-float rational enclosures for Foster–Estes, outward-rounded interval Krawczyk contraction for orbit determination (with a full exact-dyadic cross-check of `H`, the observation Jacobian, left inverse and Krawczyk contraction; station nominal coordinates parsed exactly from decimal strings into dyadics), certified OD on real recorded SLR normal points, real recorded EISCAT UHF radar track fit, multi-orbit LAGEOS-1 SLR fit, cell-to-cell degree-2 local-expansion interval FMM certification with rigorous source and local Taylor remainders and exact-dyadic cross-check on all 544 targets, validated nonlinear quadratic fragmentation collapse brackets on MASTER-8 shells using GCAT box projected-area payload equivalent diameters and NASA SEM debris equivalent diameters (main monotone interval collapse `[1, 3]` years; tangent-Jacobian linear sensitivity `rho [7.216057926218, 19.963038511042]`, collapse `[1, 3]` years), interval branch-and-bound over 3D burn and navigation-uncertainty boxes under declared two-body+J2 dynamics, and a catalog-wide interval Foster–Estes P_c screen under declared covariance/HBR turn nominal predictions into all-states-in-declared-box bounds with stated scope limits.
8. **Malicious-secure multiparty screening and threshold sharding** — three-operator authenticated screened exchange with pairwise MACs, commitments, transcript binding and verified equivocation abort proofs, plus 5-of-8 Shamir threshold attestation and Byzantine shard tamper/drop recovery over the full 14,577-object catalog.

## Demo

`demo/orbit_rev_showcase.mp4` is a dark 1080p30 H.264 MP4 (30 s) rendered from pure Rust framing code with four 7.5-second scenes, fade transitions, a title/scene/timecode chrome and a live segmented timeline. `demo/orbit_rev_showcase_4k60.mp4` is the 40 s 4K60 cinematic cut with real typography, analytically antialiased graphics, an upgraded Earth shader, a 48 kHz stereo soundtrack synthesised in Rust, an intro title card and a metric-card outro (`make demo_hq`; font atlases are regenerated with Swift/CoreText when missing):

1. **ORBIT SHELL** — a 3D Earth and three LEO orbital shells with 48 constellation satellites and 180 Kessler debris fragments, while orbit energy, momentum and angular-momentum conservation receipts stay at zero.
2. **BLIND SCREENING** — two sealed operators on crossing orbits approach a predicted TCA while garbled conjunction screening and a differential-privacy budget run without revealing classified ephemerides.
3. **ANE AVOIDANCE** — the autonomous tick-13 thruster burn fires, the predicted miss distance improves `3 -> 10`, and the debris cloud passes clear.
4. **REVERSE-TIME REWIND** — the exact map trajectory plays forward and then rewinds tick-for-tick back to the breakup origin `(7,-5,3)` with status readouts `MAX DELTA = 0.000000` and `STATE RECOVERED`.

## License

Released under the same source-available proprietary license as Coyote-Apple and Bad Apple. See `LICENSE` for the full terms. For commercial licensing and permissions: savagetism@icloud.com.

## Foundational references

1. D. Hernandez and E. Bertschinger, "Symplectic integration for the collisional N-body problem", arXiv:1503.02728.
2. D. Hernandez, "A reversible symplectic integrator for collisional N-body systems", arXiv:1902.03684.
3. R. Landauer, "Irreversibility and heat generation in the computing process", *IBM Journal of Research and Development* 5, 183-191 (1961).
4. C. H. Bennett, "Logical reversibility of computation", *IBM Journal of Research and Development* 17, 525-532 (1973).
5. "Collision Risk Analysis for LEO Satellites with Confidential Orbital Data", arXiv:2501.09397.
6. "Encrypted Computation of Collision Probability for Secure Satellite Conjunction Analysis", arXiv:2501.07476.
7. "An Orbital House of Cards: Frequent Satellite Close Conjunctions", arXiv:2512.09643.
8. "Deterministic Conjunction Tracking in Long-term Space Debris Simulations", arXiv:2203.06957.
9. "Fast Multipole Methods for N-body Simulations of Collisional Star Systems", arXiv:2012.02207.
10. "Quantum Foundations of Classical Reversible Computing", arXiv:2105.00065.
11. "Garbage-Free Reversible Computing Systems from Abstract Design to Physical Gate-Level Implementation", arXiv:2309.11832.
12. A. Shamir, "How to share a secret", *Communications of the ACM* 22(11), 612-613 (1979).
13. S. M. Rump, "Verification methods: rigorous results using floating-point arithmetic", *Acta Numerica* 19, 287-449 (2010).
