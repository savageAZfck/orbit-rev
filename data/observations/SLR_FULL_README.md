# Multi-orbit recorded SLR observations (LAGEOS-1)

`lageos1_20261225.np2` and `lageos1_20261226.np2` are verbatim copies of the
EUROLAS Data Center (EDC) CRD v2 normal point files for LAGEOS-1
(NORAD 8820, ILRS 7603901, COSPAR 1976-039A) for 2026-12-25 and 2026-12-26.
They are produced by the ILRS network and are not modified.

- Source URL pattern: `https://edc.dgfi.tum.de/pub/slr/data/npt_crd_v2/lageos1/2026/lageos1_<YYYYMMDD>.np2`
- Dataset browser: `https://edc.dgfi.tum.de/pub/slr/data/npt_crd_v2/lageos1/2026/`
- Fetched: 2026-12-27 UTC
- `lageos1_20261225.np2`: 18,100 bytes, SHA-256
  `10c25d146dbf5f722228a321e286abfbd7fb7d3f5c91f8548f4d2219e8579526`, 70 normal points
- `lageos1_20261226.np2`: 26,499 bytes, SHA-256
  `a85800d03dcc8abf65f9b07b653785a0daf4e977fc4a4d82de263a22abdd7449`, 109 normal points

Together they give 179 range observations over 38.218 hours (about 10 LAGEOS-1
orbits), in 30 station-pass segments, from 8 ILRS stations:
BEIL (7249), CHAL (7237), JFNL (7396), MATM (7941), SHA2 (7821), SISL (7838),
YARL (7090), ZIML (7810). `tools/recorded_slr_full.rs` verifies both SHA-256
hashes and fails closed on missing, altered, malformed, duplicate-epoch, or
out-of-range records.

Station reference-point ECEF coordinates (m), from the public ILRS station
information pages (`https://ilrs.gsfc.nasa.gov/network/stations/active/<CODE>_station_info.html`):

| Code | ID | X m | Y m | Z m |
| --- | ---: | ---: | ---: | ---: |
| BEIL | 7249 | -2148760.7559 | 4426759.5583 | 4044509.6074 |
| CHAL | 7237 | -2674387.0 | 3757189.0 | 4391508.0 |
| JFNL | 7396 | -2279755.840887 | 5004737.428914 | 3219791.659741 |
| MATM | 7941 | 4641978.864 | 1393067.472 | 4133249.431 |
| SHA2 | 7821 | -2830744.471 | 4676580.282 | 3275072.816 |
| SISL | 7838 | -3822388.355 | 3699363.566 | 3507573.117 |
| YARL | 7090 | -2389008.0 | 5043332.0 | -3078526.0 |
| ZIML | 7810 | 4331283.7 | 567549.7 | 4633140.2 |

The deterministic Gauss-Newton seed is derived from the public CelesTrak TLE
for LAGEOS-1 (`https://celestrak.org/NORAD/elements/gp.php?CATNR=8820&FORMAT=TLE`,
epoch 2026-12-27 15:08:33.6048 UTC) back-propagated with J2 secular rates to
2026-12-25 00:00 UTC. The fit is independent of the seed after convergence.

Force model: two-body + J2 + Sun/Moon third-body (low-precision analytic
ephemerides from `tools/hifi_orbit.rs`) + LAGEOS-1 cannonball SRP
(Cr*A/m = 0.000785 m^2/kg). This is not the full EGM96 geopotential and has no
atmospheric drag. The deterministic f64 global fit is certified over the full
38.218 h arc by an interval multiple-shooting Krawczyk proof on the projected
normal equations plus continuity constraints: 236 shooting segments (max
segment 1800 s), 1416 unknowns and 1416 equations
(`recorded_slr_full_krawczyk_projected_normal_equations 1`, contraction
`0.000156723778`, full-arc inclusion `1`). The certificate is for the projected
normal-equation square system with continuity constraints, not a raw
179-equation exact-root certificate. The declared 0.150 km sigma box residual
check is separate.
