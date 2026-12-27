# Space weather data

- `SW-Last5Years.csv`: CelesTrak space-weather CSV fetched 2026-12-18 from
  https://celestrak.org/SpaceData/SW-Last5Years.csv (original source NOAA/SWPC).
- `nrlmsise_satkit.rs`: pure-Rust NRLMSISE-00 translation vendored from
  https://github.com/ssmichael1/satkit/blob/main/src/nrlmsise.rs (MIT OR Apache-2.0),
  itself translated from Dominik Brodowski's C implementation of NRLMSISE-00.
  Used at the 2026-12-18 epoch with F10.7=90.9, F10.7a=112.8, Ap=5 from the CSV row.
