# Real CelesTrak TLE debris catalog snapshot

Downloaded from CelesTrak GP data (`https://celestrak.org/NORAD/elements/gp.php`)
on 2026-12-18 UTC, format TLE (CRLF line endings):

| File | Group | Objects |
| --- | --- | ---: |
| `tle_stations.txt` | `GROUP=stations` | 11 |
| `tle_cosmos-2251-debris.txt` | `GROUP=cosmos-2251-debris` | 581 |
| `tle_iridium-33-debris.txt` | `GROUP=iridium-33-debris` | 108 |
| `tle_fengyun-1c-debris.txt` | `GROUP=fengyun-1c-debris` | 1,993 |

Total: 2,693 tracked objects from three real breakup clouds plus the
stations sample. `tools/crash_model.rs` parses these TLEs directly, derives
each object's real osculating semi-major altitude and velocity vector at
epoch, and builds altitude-shell spatial densities and mean relative speeds.

Calibration reference (for the >10 cm population): ESA Space Environment
Report Issue 10 / MASTER-8 reference population, 1 February 2026:
68,450 objects > 10 cm in orbit (including about 11,300 active payloads).
The tracked catalog is a partial sample, so the derived spatial density is
scaled by 68,450 / 2,693 = 25.42. This is a population-scale calibration, not
an altitude-resolved ORDEM/MASTER fit; see the `calibration_note` receipt.
