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

RCS is not a physical diameter: it depends on shape, material, orientation and
radar wavelength. `tools/kessler_equilibrium.rs` reports RCS-equivalent area
diameters `d_eq = 2*sqrt(RCS/pi)` as an evidence basis and uses the
interquartile range of pairwise sums of measured debris `d_eq` values as an
HBD scenario bracket. That scenario is not a confidence interval and not a
measured physical size; the declared `[0.10, 0.40] m` HBD envelope remains the
conservative main model because payload RCS coverage is sparse and the
measured payload RCS values are much larger.
