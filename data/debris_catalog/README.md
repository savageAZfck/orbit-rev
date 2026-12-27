# Real CelesTrak TLE debris-cloud snapshot

Downloaded from CelesTrak GP data (`https://celestrak.org/NORAD/elements/gp.php`)
on 2026-12-18 UTC, format TLE (CRLF line endings):

| File | Group | Objects |
| --- | --- | ---: |
| `tle_stations.txt` | `GROUP=stations` | 11 |
| `tle_cosmos-2251-debris.txt` | `GROUP=cosmos-2251-debris` | 581 |
| `tle_iridium-33-debris.txt` | `GROUP=iridium-33-debris` | 108 |
| `tle_fengyun-1c-debris.txt` | `GROUP=fengyun-1c-debris` | 1,993 |

The full multi-group catalog (Starlink, OneWeb, GEO, navigation, weather,
stations and breakup clouds; 14,577 unique objects) lives in
`../catalog/`. `tools/crash_model.rs` parses both directories, deduplicates
by NORAD catalog number, and fits 25 km altitude shells shell-by-shell to
the ESA MASTER-8 2026-02-01 >10 cm spatial-density profile digitized in
`../catalog/master8_2026_gt10cm_density.csv` (see `../catalog/README.md`
for provenance and the digitization calibration). This replaces the earlier
single population-scale factor with an altitude-resolved calibration.
