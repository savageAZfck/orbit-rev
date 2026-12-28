# Recorded EISCAT UHF radar observations (PROBA-1)

`eiscat_proba1_20101201.csv` contains real recorded EISCAT UHF radar
measurements of PROBA-1 (NORAD 26958) on 2010-12-01, transcribed verbatim
from the public Sixth European Conference on Space Debris talk:

- J. Markkanen, T. Nygren, M. Markkanen, "New high accuracy determination of
  range and range rate of satellites from EISCAT radar data taken during
  2010 SSA CO-VI campaign", 6ECSD, Darmstadt, 2013.
- URL: `https://portal.eiscat.se/jussi/spade/6ECSD_markkanen_talk.pdf`
- PDF SHA-256: `84ca1fed4b415a8caf9e72ff1ca2f26723fc4b44aefc1998b211263071327d8a`
- Companion paper URL: `https://portal.eiscat.se/jussi/spade/6ECSD_markkanen_paper.pdf`
- Paper SHA-256: `83ae342c249baf89edc7d3aacb04d56f5fd968911dabd939ba0c265508b14d89`

The CSV has four epochs from the 82.52 s pass. Rows 1-3 are the original
analysis values on page 1 (event number, antenna azimuth/elevation, fitted
range and range-rate with their reported standard deviations). Row 4 is the
high-resolution fit on page 19 at 16:30:02.920 UTC (`R = 988000.58(27) m`,
`V = -450.584(16) m/s`); its antenna pointing `UHF<48.9/31.2>` is displayed on
page 3 at 16:30:02.900 UTC with 0.1 degree resolution. Range is one-way
monostatic radar range; range-rate is positive receding. The CSV SHA-256 is
`b8e0b55f678a3e8b10fa7f451b1de216b1864dbba82a24248df8dd9025f029ba`
and is checked by `tools/recorded_radar.rs` before parsing.

Station coordinates are the EISCAT official Tromso UHF site values
(69.5847 deg N, 19.2194 deg E, 86.28 m altitude) published at
`https://old.eiscat.se/`; the 6ECSD paper notes that the official coordinates
differ from modern GPS coordinates by several tens of metres. The fit box
declares 0.10 km range, 0.8 m/s range-rate and 0.10 degree angle model-error
terms in addition to the published statistical sigmas.

The tool fits a 6D two-body + J2 state by deterministic Levenberg-Marquardt
over the 16 observations, reports physical residuals, and verifies every
observation lies inside the declared residual box. It certifies outward-rounded
interval Krawczyk inclusion on the recorded central observable values
(`recorded_radar_interval_krawczyk_inclusion 1`, contraction `0.574298780359`).
The declared sigma/model-error residual box is checked separately and is not
folded into the point-observable Krawczyk box. Certified interval Krawczyk for
modeled radar geometry is provided separately by `tools/certified_od.rs`, and
recorded SLR normal-point certification by `tools/recorded_od.rs`.
