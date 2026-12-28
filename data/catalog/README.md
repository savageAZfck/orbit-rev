# Real CelesTrak catalog snapshot and MASTER-8 altitude profile

Downloaded from CelesTrak GP data (`https://celestrak.org/NORAD/elements/gp.php?GROUP=<group>&FORMAT=tle`)
on 2026-12-18 UTC; CRLF line endings. Duplicates by NORAD catalog number are
removed inside `tools/crash_model.rs` (and `tools/fmm_catalog.rs`).

| File | Group | TLE objects |
| --- | --- | ---: |
| `celestrak_starlink.tle` | `starlink` | 10,536 |
| `celestrak_oneweb.tle` | `oneweb` | 651 |
| `celestrak_geo.tle` | `geo` | 550 |
| `celestrak_weather.tle` | `weather` | 74 |
| `celestrak_beidou.tle` | `beidou` | 37 |
| `celestrak_gps-ops.tle` | `gps-ops` | 32 |
| `celestrak_galileo.tle` | `galileo` | 32 |
| `celestrak_stations.tle` | `stations` | 11 |
| `celestrak_cosmos-1408-debris.tle` | `cosmos-1408-debris` | 2 |
| `../debris_catalog/tle_fengyun-1c-debris.txt` | `fengyun-1c-debris` | 1,993 |
| `../debris_catalog/tle_cosmos-2251-debris.txt` | `cosmos-2251-debris` | 581 |
| `../debris_catalog/tle_iridium-33-debris.txt` | `iridium-33-debris` | 108 |
| `../debris_catalog/tle_stations.txt` | `stations` (duplicate of catalog file) | 11 |

Unique objects across both directories: **14,577**.

## MASTER-8 >10 cm reference profile

`master8_2026_gt10cm_density.csv` contains the 72-point LEO spatial-density
profile for objects >10 cm, MASTER-8 reference population 2026-02-01,
**all objects** (solid dark-blue curve), digitized directly from the PDF
vector path of Figure 2.10 in:

ESA, *ESA's Annual Space Environment Report*, Issue 10 Revision 1,
2026-09-08, page 32/152 (PDF page 31),
`https://www.sdo.esoc.esa.int/environment_report/Space_Environment_Report_I10R1_20260908.pdf`.

Axis calibration used for digitization: vertical gridlines at 250, 500, ...,
2000 km (x = 229.5408 pt + (alt - 250 km) / 0.1050044 pt/km); horizontal
gridlines at 10^-9, 10^-8, 10^-7 km^-3 (y = 490.2059 pt, 449.5770 pt,
408.9481 pt; 40.6289 pt per decade). The profile spans 212.5-1987.5 km in
25 km steps. Peak density is 2.491e-7 km^-3 near 550-575 km; the 800 km
debris belt appears as a secondary peak.

`tools/crash_model.rs` fits every 25 km shell to this curve: raw catalog
density = real object count / shell volume; completeness = MASTER-8 density /
raw density; calibrated shell flux = MASTER-8 density * mean real relative
speed. The 2026 MASTER population includes about 11,300 active payloads and
68,450 objects >10 cm (ESA report Section 2.4).

## CelesTrak SATCAT RCS extract (`satcat_rcs.csv`)

`satcat_rcs.csv` is a pinned filter of the public CelesTrak SATCAT CSV
(`https://celestrak.org/pub/satcat.csv`), fetched 2026-12-27 UTC and restricted
to the 14,577 unique NORAD catalog numbers in `data/catalog/` and
`data/debris_catalog/`. Columns: `norad_cat_id,object_type,rcs_m2,apogee_km,perigee_km`.
All 14,577 catalog objects are present. The `rcs_m2` field is the published
radar cross-section in square metres (median RCS per CelesTrak/Space-Track
format notes); blank means no published RCS. Coverage: 2,968 of 14,577 objects
have RCS (2,608 of 2,681 debris objects, 360 of 11,896 payload objects).
SHA-256: `e6b4266909cc1c8d5e9b52fc9d64d45dc64040675d6dfd44182efa2b3d3d5dcc`
(verify the file on disk; the actual pinned hash is reported in the tool log).

## GCAT physical object dimensions (`gcat_sizes.csv`)

`gcat_sizes.csv` is a pinned filter of Jonathan McDowell's public General
Catalog of Artificial Space Objects (GCAT) `satcat.tsv` snapshot (2026-12-19
16:16 UTC update), downloaded from the public CTP Space Systems mirror
`https://ctp-space-systems.github.io/data/gcat/tsv/cat/satcat.tsv` on
2026-12-27 UTC. Source file size 19,302,139 bytes, SHA-256
`28f7382f5bc2577dc3b2fd563d31e98737fa92195fa166067bef305643282780`.
The extract keeps all 14,577 catalog NORAD IDs and the GCAT
`Type, Length, LFlag, Diameter, DFlag, Span, SpanFlag` columns (metres).
GCAT documents Length as the main-body longest dimension, Diameter as the
second body dimension, and Span as the largest dimension across appendages
(solar arrays, booms, antennas); flags `?` mark estimates documented as good to
about 20 percent. Every payload has dimensions (306 unflagged, 11,590 flagged);
GCAT has no dimensions for debris (0.0). SHA-256 of the filtered file:
`2e96800c67b73ebb8bfc921dbcbd865f519ae3fd1e30c59314b6bcc7390e2493`.

## NASA Size Estimation Model table (`nasa_sem_mie.csv`)

`nasa_sem_mie.csv` pins the 23-point NASA SEM Mie-resonance curve
`x_over_lambda = characteristic_length/wavelength` versus
`z_over_lambda2 = RCS/wavelength^2`, from NASA-Handbook 8719.14 Table 4.4-4
and NASA/TP-2019-28719 (Haystack 2014-2017) Table 3-6. The tool uses the NASA
Rayleigh branch `x = (4z/(9*pi^5))^(1/6)` below the table, log-log
interpolation in the Mie region and the optical branch `x = sqrt(4z/pi)` above
it. SHA-256: `6a77f2fa108d4682e34b14354a6890a63f55262bacc53fa4150891a4b0f01ff5`.

## Calibrated Kessler cross-section model

`tools/kessler_equilibrium.rs` uses these real data as the main model, not a
side scenario. Payloads use a rectangular-box mean isotropic projected area
`A = (L*D + L*S + D*S)/2` and equivalent hard-body diameter `d_eq = 2*sqrt(A/pi)`;
each GCAT dimension carries its own +/-10% model interval when unflagged and
+/-20% when its flag is `?` (median `d_eq = 9.046167 m`). Debris use SATCAT
median RCS passed through the NASA SEM physical characteristic-length
calibration over the documented SSN radar wavelength interval 0.03-0.68 m
(X-band to UHF), the NASA-documented +/-3 dB SEM RCS scatter, and a +/-10% SEM
calibration interval; the 73 debris objects without RCS are bounded by the
measured debris range in their own 25 km shell (all 73 shell-local, 0 global
fallbacks). Each 25 km shell gets a mean pair collision cross-section computed
from the measured equivalent-diameter distribution (payloads plus measured
debris, with the untracked MASTER-8 remainder using the measured debris
distribution) and interval MASTER-8 population weights. The main yield interval
`[1993, 3000]` uses 1993 (maximum surviving tracked breakup cloud) as the
observed lower bound and 3000 as a declared upper cap; the legacy uniform
[0.10, 0.40] m HBD envelope and the global debris RCS IQR are kept only as
tangent-linear sensitivity comparisons. The main nonlinear quadratic
fragmentation model certifies collapse years in `[1, 3]` by monotone interval
endpoint iteration; its true tangent-Jacobian linear sensitivity gives rho in
`[7.216057926218, 19.963038511042]` and collapse years in `[1, 3]`, versus the
legacy declared-envelope sensitivity `[74, 3796]` years and RCS scenario
`[386, 1444]` years. Scope: every collision produces the calibrated >10 cm
yield, fixed local 0.70/0.15/0.15 shell coupling, no cross-shell collisions,
no fragment lifetimes.
