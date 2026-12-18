# orbit-rev

Real-time, exact-reversible 3D orbital mechanics and Kessler-syndrome space-debris collision prediction and avoidance engine in pure `coyote-apple` (`.cy`) kernels and Rust. It runs the forward orbital propagator, the adjoint orbital-parameter fitter and every reversible gate netlist on bare Apple Neural Engine silicon (`HWX/e5rt` through `mil_infer` with wired IOSurface buffers), with zero Python, zero CoreML, and zero external scientific libraries. `ffmpeg` is used only to encode the demo MP4.

Every reversible kernel passes `check`, `revcheck` with `max|Δ| 0.000000`, `rev_emit` with `garbage_bits_max 0` and `landauer_floor_joules 0.0` (`0.000e0 J`), structural Verilog with exactly one `assign` per gate, and bit-exact three-plane parity (`Verilog sim == Coyote VM == HWX/e5rt ANE`).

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
| `tools/gen_orbit.rs` | Deterministic pure-Rust generator for all `.cy` sources, matrices, vectors, VM wrappers and the 4 MiB state file. |
| `tools/ane_orbit/` | Bare `HWX/e5rt` builder, single-tick parity runner, 10,000-tick wired-IOSurface benchmark (`bench`) and 4 MiB constant-state graph check (`wallcheck`). |
| `tools/orbit_udp.rs` | Zero-allocation fixed-ring UDP space-surveillance radar telemetry receiver with CRC, token, replay, length and bounds rejection plus bit-exact orbital-state rollback. |
| `tools/orbit_witness.rs` | Pure-Rust mutual SHA-256 witness, seam-continuity check and single-bit tamper test for the two constellation shards. |
| `tools/hifi_orbit.rs` | Operational pure-Rust Cowell RK4 propagator: EGM96 8x8 spherical harmonics (GMST), US Standard Atmosphere 1976 drag, SRP with shadow, Sun/Moon third-body; full 2D Foster–Estes probability with encounter-plane covariance projection and Monte Carlo cross-check. |
| `tools/fmm_catalog.rs` | Real 3D FMM (octree monopole/dipole/quadrupole + local expansion) validated against direct summation, 25,000-object catalog screening, spatial hash checked against brute force, full 2D Foster–Estes for closest pair, and real TLE catalog scan. |
| `tools/crash_model.rs` | Calibrated kinetic-theory orbital debris flux and CRASH-clock model over 2,693 real CelesTrak debris TLEs with altitude shells, MASTER-8 population calibration and deterministic Monte Carlo expected-event check. |
| `data/egm/`, `data/tle/`, `data/cdm/`, `data/debris_catalog/` | EGM96 coefficients, real CelesTrak TLE snapshots + SGP4 reference states, NASA CARA CDM source extract, and real debris-cloud TLE catalog with provenance. |
| `tools/verilog_export/` | Structural Verilog emitter (`1 assign` per gate), gate-level simulator and thermodynamic Landauer certificate generator. |
| `demo/render.rs`, `demo/gfx.rs`, `demo/scenes.rs` | Pure-Rust raw RGB renderer (5x7 bitmap font, antialiased rings and glows, 3D orbital projection, per-pixel Earth sphere, exact map rewind trajectory) piped to `ffmpeg` for `demo/orbit_rev_showcase.mp4` (1080p30). |
| `demo/render_hq.rs`, `demo/hq/`, `demo/gen_font_atlas.swift` | 4K60 cinematic renderer: analytical antialiasing, CoreText font atlases, fbm Earth shader with clouds/city lights/atmosphere, nine worker threads with in-order frame delivery, procedural 48 kHz stereo soundtrack synth and H.264/AAC encode for `demo/orbit_rev_showcase_4k60.mp4`. |
| `tests/prove_*.sh` | Fail-closed harnesses for every proof gate. |

## Measured receipts

Recorded from this machine. Values come from `artifacts/` logs generated by the proof targets.

### Kernel, gate and parity summary

| Kernel / function | Rev pairs | Gates | Parity fields | Single-tick ANE latency |
| --- | ---: | ---: | ---: | ---: |
| `orbit_symplectic` `step` | 6 | 29,214 | 21 | 68.292 µs |
| `debris_rewind` `step` (+ `secondary_breakup`) | 5 | 61,857 | 36 | 43.167 µs |
| `orbit_revtrain` `orbit_revtrain_step` | 4 | 43,341 | 24 | 46.167 µs |
| `enc_conjunction` `conjunction_eval` | 2 | 34,060 | 31 | 45.667 µs |
| `enc_conjunction` `ephemeris_release` | 2 | 18,068 | — | — |
| `constellation_mesh` `shard_a_step` (+ `multipole_open`) | 3 | 556,224 | 256 packed (512 objects) | 46.166 µs |
| `constellation_mesh` `shard_b_step` | 3 | 556,224 | 256 packed (512 objects) | 46.125 µs |

All kernels: `revcheck max|Δ| 0.000000`, `rev_emit garbage_bits_max 0`, `landauer_floor_joules 0.0`, structural Verilog `assign_per_gate=1`, zero behavioral constructs, three-plane parity exact.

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

`make audit_bundle` writes `artifacts/audit/` (about 132 files): generated `.cy` sources, `.vec` vectors, structural netlists `*.net.json`, adiabatic cost `*.adi.json`, emitted structural Verilog `*.v` (one `assign` per gate), Landauer certificates, proof/ANE logs, expected simulator outputs and `SHA256SUMS.txt`. `make verify_audit` needs only standard Rust/Unix tools (no `coyote-apple`, no `mil_infer`, no ANE): it checks the SHA-256 manifest, rebuilds `tools/verilog_export`, re-runs `cert` and `sim` for all six netlists, and passes `PASS verify_audit`.

### B1. Encrypted Foster-Estes / Alfano collision probability with garbled B-plane projection

`enc_conjunction` carries 31 encrypted fields. The garbled reversible `conjunction_eval` step updates the encrypted B-plane states and accumulates the full 2x2 encounter-plane covariance across the 8 eval ticks (`cov_acc_xx 200`, `cov_acc_yy 128`, `cov_acc_xy -24`) together with `proj_var 376`, `bpx 8`, `bpy -12`. The kernel now evaluates the **full 2D Foster–Estes disk integral** over the full covariance and combined hard-body radius 4 in `.cy` host code (`pc_full_fe`, deterministic 40x80 polar quadrature with f64): measured `enc_pc_full_foster_estes_ppm 26241.357`, matching the independent Rust reference `fe_pc_synthetic_ppm 26241.282` and Monte Carlo `26152.3 ± 89 ppm` (`fe_pc_mc_delta_ppm 88.949`). The older scalar Padé [2/2] post-check is retained as a comparison (`enc_pc_fixed_ppm 758363`, absolute error ≤600 ppm on x ≤1) and is clearly labelled as not a disk integral. The probability evaluation remains a host post-process on garbled outputs because reversible gates are linear; the encrypted inputs and covariance accumulation are inside the garbled circuit. `enc_pc_wrong_key_collisions 0`; `conjunction_eval` 34,060 gates / 31 fields; `enc_rev` raises `gates=[34060 18068]`, `wrong-key collisions=0`; ANE parity 45.667 µs.

Real-data validation: `tools/hifi_orbit` evaluates full 2D Foster–Estes on the public NASA CARA ICON conjunction (NASA/SP-20205011318 Rev 2 Vol 2, Appendix N, HBR 4.5 m, published Pc 1.601e-4): measured `fe_pc_nasa_cdm_ppm 159.577` vs published `160.100` ppm (0.33% error, using ITRF→J2000 GMST + inverse IAU-1976 precession; nutation ignored and Appendix covariance rounded).

### B2. Reversible CRASH-Clock cascade and secondary breakup

`debris_rewind` adds 36 fields, a reversible `secondary_breakup` XOR spawn and a 48-tick deterministic cascade. What the kernel actually computes: it propagates 5 objects (satellite, fragments A/B, secondary fragments P/Q) and each tick evaluates all 10 pairwise squared miss distances in lattice units. It counts close-conjunction exposures (pair miss² ≤ 8), records the first post-spawn exposure as collapse, and records the minimum miss² among the 3 primary pairs before spawn. Measured receipts: `crash_clock_metric close_conjunction_exposure_rate`, horizon 48 ticks, threshold miss² 8, 10 pairs, `crash_clock_conjunction_events 40`, mean interval `crash_clock_interval_milliticks 1200` (= 48000/40), `crash_clock_collapse_tick 14` (time s 14, after the reversible spawn at tick 8), `cascade_events 5` (post-spawn exposures), `cascade_spawn_tick 8`, `cascade_spawns 1`, `cascade_fragments 4`, `cascade_primary_trigger_pair_id 3` (sat–A = 1, sat–B = 2, A–B = 3), `cascade_primary_trigger_tick 3`, `cascade_primary_trigger_miss2 0`, `cascade_stored_snapshots 0`, `cascade_rewind_max_delta 0`, `cascade_recovered 1`. This kernel event counter remains a deterministic cascade diagnostic. The physically calibrated debris-flux CRASH clock now lives in `tools/crash_model.rs` and is verified by `make prove_operational` over 2,693 real CelesTrak debris-cloud TLEs: `crash_model calibrated_kinetic_debris_flux_shell_model`, density shape from real objects scaled to ESA MASTER-8 >10 cm population (68,450 objects, Feb 2026, factor 25.42; tracked-fragment shape calibration, not an altitude-resolved ORDEM/MASTER fit), `debris_flux_per_m2_year 4.449426e-4`, `reference_shell_flux_per_m2_year 1.62573e-4`, `crash_clock_years_per_satellite 615.108`, `crash_clock_constellation_years 0.061511` for 10,000 satellites × 10 m² at 800±50 km, expected 16.26 collisions/year, Monte Carlo 100 years: 1,494 hits vs 1,500.46 expected. Original single-conjunction receipts stay bit-identical (miss 3→10, dV 12, origin (7,-5,3), max|Δ|=0).

### B3. Reversible multipole-style cell-opening transfer in the constellation mesh

`constellation_mesh` adds a fixed-depth (3-level), branchless, reversible cell-opening transfer stencil (`multipole_open`) inside each of the 8 r-slices of the 256 packed lanes. Each of the 3 levels takes a source row y = 1, 2, 4, adds it to row 0, and subtracts it from mirror row y = 7, 6, 5, so each transfer is zero-sum. This reversible kernel stencil is a conservative linear moment-transfer layer, not a full gravity solver. A real 3D FMM now lives in `tools/fmm_catalog.rs` (octree monopole/dipole/quadrupole moments, cell-cell M2L into a quadratic local expansion, downward evaluation, P2P near leaves, theta 0.50, MAC 3.0, leaf max 32): validated against direct O(N²) at N=256/512/1024 with relative RMS error 5.8e-5/8.7e-5/5.0e-5 and max error 4.2e-4 at N=1024. It runs a 25,000-object LEO catalog in ~444 ms across 2,872 cells / 5 levels (vs estimated 2,438 ms direct, ~5.5×), screens 97 pairs within 50 km in ~11 ms, matches brute force exactly on a 2,000-object/300 km check (156 pairs), computes full 2D Foster–Estes for the closest pair (`fe_pc_top_ppm 0.337061`), and scans 2,693 real CelesTrak debris/stations objects. Measured reversible kernel receipts: `multipole_model conservative_cell_opening_stencil`, order 2, depth 3, 32 cells (8 r × 4 j), 256 packed lanes, `multipole_transfer_ops 192` (= 3 levels × 32 cells × 2 ops), `mesh_ops_per_tick 320` (= 128 base shear ops + 192 transfer ops), `multipole_total_momentum_delta 0` on the `multipole_open` step, seam delta 0, 3 rev pairs, `shard_a_step`/`shard_b_step` 556,224 gates each, single-bit tamper still detected, mesh ANE parity 46.2 µs / 46.1 µs, rewind max|Δ|=0.

### Validated operational engines

`make prove_operational` builds and runs three pure-Rust tools with measured receipts:

- **High-fidelity propagation (`tools/hifi_orbit.rs`):** Cowell RK4 with EGM96 8x8 full spherical harmonics (GMST rotation), US Standard Atmosphere 1976 piecewise drag with co-rotating atmosphere, SRP with cylindrical shadow, and analytic Sun/Moon third-body gravity. Checks: two-body one-orbit position error 8.76e-7 km, energy drift 2.25e-11 km²/s², step convergence 20 s vs 10 s over 6 h = 1.5e-3 km. Real TLE cross-check against independent SGP4 states (8 satellites, 16 cases at 0/6/24 h): `hifi_tle_rms_6h_km 24.625`, `hifi_tle_rms_km 309.305`, max 1221.46 km — honest model-to-model difference (SGP4 analytic mean elements vs numerical full-force propagation with default drag), not fitted agreement.
- **Full Foster–Estes P_c:** deterministic quadrature validated against Monte Carlo and against the public NASA CARA ICON CDM (159.577 vs 160.100 ppm, 0.33%).
- **Real FMM + 25k catalog (`tools/fmm_catalog.rs`):** errors and timings above; real catalog deduplication fix scans the 2,693-object CelesTrak debris/stations set (186 pairs within 50 km; min round-off artifact noted in tool output).
- **Calibrated debris flux (`tools/crash_model.rs`):** real TLE shell distribution scaled to ESA MASTER-8 >10 cm population; flux and CRASH clock above.

Honest boundaries: EGM96 is truncated to 8x8 (not 36x36); no Orekit/STK executable was available, so validation uses real CelesTrak TLEs with independent SGP4 states and the published NASA CARA CDM; drag/SRP use standard analytic models, not JBH09/NRLMSISE-00 with space-weather data; the debris flux calibration matches the tracked-fragment shape to the MASTER-8 population, not an altitude-resolved ORDEM/MASTER fit; reversible `.cy` kernels remain linear gate-exact, while nonlinear physics, full Foster–Estes and FMM run in the native Rust engines.

### Updated demo receipts

`demo/scenes.rs` (1080p30) and `demo/hq/scenes.rs` (4K60) show the measured receipts: quantization scale/drift; garbled B-plane projection with host Padé 2/2 `P_c 758363 PPM` and projected variance 376; CRASH close-conjunction exposure 40 events / collapse tick 14 / trigger pair 3 tick 3; and the 3-level multipole stencil with 192 transfer ops / 320 ops per tick / mesh momentum delta 0.

## Theoretical grounding

1. **Collisional Kepler-splitting symplectic integrator** — `src/orbit_symplectic.cy` combines a central-body Kepler drift (`x += v`, exactly reversible and angular-momentum preserving for central kicks) with pairwise equal-and-opposite integer gravity kicks along the separation vector, folded in a kick-then-drift symmetric split. The integer map has an exact discrete quadratic orbital invariant (Hernandez & Bertschinger, arXiv:1503.02728; Hernandez, arXiv:1902.03684), preserves total linear and angular momentum exactly in integer arithmetic, and gives exact reversal (`revcheck max|Δ| = 0`) with no floating-point secular drift. Phase-space close-encounter switching is an XOR velocity-exchange permutation that conserves kinetic energy and momentum exactly.
2. **Zero-checkpoint collision origin rewind and Kessler cascade forensics** — `src/debris_rewind.cy` propagates a satellite and two breakup fragments forward, predicts a conjunction at the TCA tick, triggers an autonomous avoidance thruster burn (`delta_v_burn`), and then runs the compiler-derived inverse backward in time (`uncall`) with zero saved orbital snapshots (`stored_snapshots 0`). Scanning reversed fragment separation pinpoints the exact breakup origin `(7,-5,3)` at epoch 0 with `rewind_max_delta 0`, following the reversible-computing lineage of Bennett (1973).
3. **On-chip `revtrain` atmospheric-drag and J2 perturbation orbit determination** — `src/orbit_revtrain.cy` updates drag and J2 harmonic model parameters from noisy ground-radar/TLE observations with constant-memory reverse-time adjoint gradients on a 4 MiB constant-state `HWX/e5rt` graph, using SALC log-cosh simultaneous-source encoding, cycle-skip-immune alignment and adaptive Tikhonov + blocky TV regularization, and proves bit-exact `uncall` unlearning back to the birth orbital parameters (`unlearn_max_delta 0`).
4. **Blind multi-operator conjunction screening** — `src/enc_conjunction.cy` lowers pairwise conjunction screening (`miss_distance`, `time_of_closest_approach`, `collision_probability`) through `coyote-apple enc_rev` Yao garbled circuits with zero wrong-key label collisions and a sequential randomized-response differential-privacy budget that fails closed when the declared budget is exceeded.
5. **Constellation mesh witnessing** — `src/constellation_mesh.cy` splits a 1,024-object LEO constellation and debris cloud across two `meshnode` shards with a translation-invariant seam update, SHA-256 boundary continuity witness, mutual attestation transcript and single-bit tamper detection.
6. **Logical reversibility and thermodynamic floor** — every kernel compiles to a zero-garbage reversible gate netlist; `rev_emit` and `verilog_export` report `garbage_bits_max 0` and `landauer_floor_joules 0.0` per Landauer (1961) and Bennett (1973).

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
