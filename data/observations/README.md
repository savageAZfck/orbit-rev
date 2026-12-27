# Recorded satellite laser ranging observations

`gracefo1_20260513.np2` is a verbatim copy of the EUROLAS Data Center
(EDC) normal point file for GRACE-FO-1 (NORAD 43476, ILRS 1804701) for
2026-05-13. It is `CRD v2` (`H1 CRD 2`) text produced by the ILRS network.

- Source URL: `https://edc.dgfi.tum.de/pub/slr/data/npt_crd_v2/gracefo1/2026/gracefo1_20260513.np2`
- Dataset browser entry: `https://edc.dgfi.tum.de/en/data/npt2/` (EUROLAS Data Center, DGFI-TUM)
- Fetched: 2026-12-27 UTC
- SHA-256: `f346bd7e5ba2bd187feee7dcf3300f19f67a6c278a0a4bd1a5543bf859547e3d`
- Size: 34,641 bytes, 512 lines

The file is not modified. `tools/recorded_od.rs` reads the `11` normal
point records (seconds of day UTC, time-of-flight in seconds) for the
13:18-13:22 UTC pass tracked simultaneously by three ILRS stations:
SISL (7838, Simosato), TKBL (7306, Tsukuba) and CHAL (7237, Changchun).
Range is `c * tof / 2` with `c = 299792.458 km/s`. The tool verifies the
pinned SHA-256 before use and fails closed on a mismatch or malformed record.

Station reference-point ECEF coordinates (km, ITRF approximate positions)
are from the public ILRS site information pages:

| Code | Station | DOMES | X km | Y km | Z km | Source |
| --- | --- | --- | ---: | ---: | ---: | --- |
| SISL | Simosato | 21726S001 | -3822.388355 | 3699.363566 | 3507.573117 | https://ilrs.gsfc.nasa.gov/network/stations/active/SISL_station_info.html |
| TKBL | Tsukuba | 21797S001 | -3961.641028 | 3308.774456 | 3734.291464 | https://ilrs.cddis.eosdis.nasa.gov/network/stations/active/TKBL_station_info.html |
| CHAL | Changchun | 21611S001 | -2674.387000 | 3757.189000 | 4391.508000 | https://ilrs.cddis.eosdis.nasa.gov/network/stations/active/CHAL_station_info.html |

The station ECEF orientation uses GMST Earth rotation with the same
formula as `tools/certified_od.rs`. No Earth orientation corrections
beyond the declared box terms are applied.
