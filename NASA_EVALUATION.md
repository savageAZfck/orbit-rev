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
     published probability. Recomputed full Foster–Estes gives **159.577 ppm**
     against published **160.100 ppm** (0.33% difference); the CDM-parsed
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
     snapshots. Its integer mul/div arithmetic is VM-level; the affine
     `rev_emit` gate emitter does not lower mul/div, so it has no structural
     Verilog/ANE plane (documented boundary).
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
     ISS (NORAD 25544) reference state from `data/tle/sgp4_ref.json` with real
     ground-radar geometry (Eglin AN/FPS-85, Haystack, NASA Wallops; WGS84
     stations, GMST rotation, topocentric range/range-rate and east/north
     direction cosines, 20 tracks / 80 observables, 10° elevation mask);
     bounded-noise interval box at the declared sigmas, box-scaled contraction
     `0.313941635553`, position radius `1.096344 km`, velocity radius
     `0.00705602 km/s`, truth-in-box, out-of-sigma and tampered observations
     rejected. Scope: synthetic bounded-noise measurement boxes around the
     declared radar-geometry two-body model; existence and uniqueness are
     certified for every measurement in the declared sigma box, not for
     recorded radar tracks.
   - `tools/certified_fmm.rs`: interval octree multipole treecode with rigorous
     remainder `M*rho^3*(4-3*rho)/(1-rho)^2/R^2`; all 512 moderate targets + 32
     sampled targets of 50,000-object LEO shell vs exact interval direct sum;
     rigorous absolute error bound `1.240001936e-3`, relative `6.439e-3`,
     direct max error `6.584515678e-5`, tight overclaim rejected.
   - `tools/kessler_equilibrium.rs`: real 72-shell MASTER-8 interval transport
     over 14,577 real objects; spectral radius `[1.000414094779,
     1.021977824830]` (growth certified), collapse year bracket `[147, 7869]`,
     decay sanity certified, perturbed straddle classified `undecided` and
     rejected.
   - `tools/certified_avoidance.rs`: interval 2D CW branch-and-bound over burn
     and 4D uncertainty box; certified plan `dv=(18,20) m/s`, minimum clearance
     `1595.306 m >= 1500 m`, nominal-only plan rejected at `1490.676 m` upper
     bound, impossible threshold/invalid box exit nonzero.
   - `tools/malicious_screen.rs`: three-operator authenticated screening with
     SHA-256 pairwise MACs, commitments, transcript binding and verified abort
     proofs; wrong-key, active cheater 1, equivocation (valid two-MAC proof),
     drop and transcript tamper all rejected.
   - `tools/catalog_shards.rs`: 14,577 real objects over 8 reversible shards
     with 7×64-object seams (15,025 records), reversible roundtrip max|Δ| 0,
     seam continuity 0, 5-of-8 Shamir threshold attestation over 2^61-1 (4
     shares rejected), shard-3 tamper and shard-5 drop detected and recovered
     with zero seam delta.

## Independent verification results

| Check | Result | Source |
| --- | ---: | --- |
| EGM96 gravity degree/order | 36 / 36 | `data/egm/egm96_36x36.txt` |
| NRLMSISE-00 density at 400 km, 2026-12-18 | 2.595232e-12 kg/m³ | `data/sw/SW-Last5Years.csv` |
| Orekit 24 h RMS, drag off (8 satellites) | 2.139 km | `data/orekit/orekit_ref.json` |
| Orekit 24 h RMS, simple exponential drag | 2.139 km | `data/orekit/orekit_ref.json` |
| Orekit 24 h RMS, NRLMSISE-00 drag | 5.586 km | `data/orekit/orekit_ref.json` |
| NASA CARA CDM recomputed full Foster–Estes P_c | 159.577 ppm | `tools/hifi_orbit.rs` + `data/cdm/cara_icon_2022.cdm` |
| NASA CARA CDM parsed self-consistency P_c | 160.123 ppm | `data/cdm/cara_icon_2022.cdm` |
| NASA CARA published P_c | 160.100 ppm | NASA/SP-20205011318 Rev 2 Vol 2, App. N |
| FMM validation relative RMS (N=4096) | 3.9e-5 | `tools/fmm_catalog.rs` |
| FMM 50,000-object speedup vs measured direct | 13.21× | `tools/fmm_catalog.rs` (timing varies by run) |
| Real catalog screened | 14,577 objects | `data/catalog/` + `data/debris_catalog/` |
| MASTER-8 reference shell flux, 800±50 km | 4.319465e-5 m⁻² yr⁻¹ | 72-shell MASTER-8 profile |
| CRASH clock, 10k sats × 10 m² at 800±50 km | 0.2315 years | `tools/crash_model.rs` |
| Zero-float certified FE Pc, synthetic case | `[26241.281866210, 26241.281866211]` ppm | `tools/certified_fe.rs` |
| Certified Krawczyk OD contraction (ISS, real radar geometry, sigma noise box) | `0.313941635553` | `tools/certified_od.rs` + `tools/interval.rs` |
| Certified FMM rigorous error upper (50k sample) | `1.240001936e-3` | `tools/certified_fmm.rs` |
| Kessler spectral radius bracket (growth certified) | `[1.000414094779, 1.021977824830]` | `tools/kessler_equilibrium.rs` |
| Kessler collapse-year bracket (10× threshold) | `[147, 7869]` | `tools/kessler_equilibrium.rs` |
| Certified avoidance clearance plan (box-certified) | `1595.306 m >= 1500 m` | `tools/certified_avoidance.rs` |
| Full-catalog reversible shards / threshold attestation | 8 shards, 14,577 objects, 5-of-8 | `tools/catalog_shards.rs` |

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
make prove
bash tests/make_audit_bundle.sh && bash tests/verify_audit.sh
```

`tools/orekit_validate/run.sh` regenerates the Orekit JSON when a JRE and the
Orekit jars are present. The committed `data/orekit/orekit_ref.json` lets the
offline proof compare against Orekit without downloading Java.

## Model scope notes

- The Orekit comparison uses EME2000/IERS 2010 and DE440 ephemerides. Our
  propagator uses GMST Earth rotation and analytic Sun/Moon positions with
  matching EGM96 36x36, SRP and NRLMSISE-00 settings. The residual 2.1 km
  (no drag) and 5.6 km (NRLMSISE-00) over 24 h is the measured frame and
  ephemeris difference, not a fit.
- Affine reversible `.cy` kernels are exact over their linear fixed-point maps
  and lower to zero-garbage gate netlists. `src/orbit_j2_drag.cy` is exact over
  integer nonlinear J2/drag handshakes on the Coyote VM (`uncall max|Δ| 0`), but
  the affine `rev_emit` emitter does not lower mul/div, so it is not claimed as
  a structural Verilog/ANE netlist.
- Certified OD observations use real ground-radar station geometry (WGS84
  stations, GMST rotation, topocentric range/range-rate and east/north
  direction cosines) and are synthetic bounded-noise measurement boxes at the
  declared sigmas around the real ISS state under the declared discrete
  two-body RK4 model. The Krawczyk inclusion with box-scaled contraction
  certifies existence and uniqueness of the state for every measurement in the
  declared sigma box; the truth image is checked inside that box, a 2-sigma
  perturbation and tampered observations are rejected, and the 10° elevation
  mask is interval-certified over the whole initial box. Recorded radar tracks
  are not claimed. Certified FMM is an interval multipole
  treecode with rigorous truncation remainder, not a cell-to-cell
  local-expansion FMM. The Kessler equilibrium operator is a linearized yearly
  transport model with declared calibration intervals, not a fitted full
  nonlinear fragmentation model.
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
- NASA CARA CDM: Appendix N, NASA/SP-20205011318 Rev 2 Vol 2, extracted to
  `data/cdm/cara_icon_2022.cdm`.
- Orekit: ESA Orekit 12.1.2 + Hipparchus 3.1 + orekit-data; Java harness in
  `tools/orekit_validate/OrekitValidate.java`.
