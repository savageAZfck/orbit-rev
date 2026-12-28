// kessler_equilibrium.rs - validated altitude-shell Kessler cascade equilibrium
// from real repository data (pure Rust std, no external crates).
//
// Model and provenance
// --------------------
// * Density profile: the 72-point ESA MASTER-8 >10 cm LEO spatial-density
//   snapshot in data/catalog/master8_2026_gt10cm_density.csv (reference epoch
//   2026-02-01, ESA Space Environment Report I10R1 Figure 2.10).  Every
//   decimal value is parsed to a binary float interval widened by one ulp and
//   then by a declared +/-2% digitisation/calibration uncertainty.
// * Real catalog: CelesTrak TLE snapshots in data/catalog/ and
//   data/debris_catalog/, deduplicated by NORAD catalog number.  Each 25 km
//   shell (200..2000 km) uses the mean pairwise relative speed of a
//   deterministic evenly-spaced sample of up to 256 real objects in that
//   shell; empty/single-object shells use the circular-orbit kinetic fallback
//   4*v_c/pi.  The TLE-derived speed carries a declared +/-1% model/epoch
//   interval.
// * Collision cross-section: the >10 cm population is represented by an
//   effective hard-body diameter interval [0.10, 0.40] m for the sum of the
//   two object radii, i.e. sigma = pi * d^2 in [0.0314, 0.5027] m^2.
// * Fragment yield: each catastrophic collision produces a declared interval
//   of [1000, 3000] >10 cm fragments (the order of the NASA Standard Breakup
//   Model for catalog-scale catastrophic collisions; this is a calibrated
//   interval, not a fitted MASTER-8 yield).
// * Transport operator P maps the shell population vector in year t to year
//   t+1.  Column j is the yearly transition for one object in shell j:
//       r_j   = n_j * sigma * v_rel_j * year   (per-object collision rate)
//       P_jj -= r_j                            (both objects lost per collision,
//                                                giving one loss per object)
//       fragments = Y * 0.5 * r_j              (per object in shell j)
//   Fragments are spread to the source shell and its two neighbours with
//   fixed rational weights 0.70 / 0.15 / 0.15 (edges: 0.85 / 0.15), a simple
//   conservative local shell-coupling kernel (column sums are 1).
//   With Y > 2 the column sum exceeds 1 and P has positive entries near the
//   diagonal; with Y < 2 the column sum is below 1.
//
// All matrix entries are built with outward-rounded interval arithmetic.
// Perron-Frobenius spectral-radius bounds use the Collatz-Wielandt inequality
// for a strictly positive velocity vector obtained by midpoint power
// iteration and widened by one ulp.  For any positive matrix A in the
// interval matrix P and any positive vector v:
//     min_i (A v)_i / v_i <= rho(A) <= max_i (A v)_i / v_i.
// The collapse time is bracketed by rigorous nonnegative interval iteration
// of the full population vector against a fixed collapse threshold equal to
// 10x the nominal initial MASTER-8 population.  A tighter fixed-endpoint
// propagation uses the monotonicity identity
//     P_lo^t n0_lo <= A^t n0 <= P_hi^t n0_hi
// for every A in the interval family and every initial vector in its box.
// Multi-year population checkpoints (1..2000 years) use this identity.
//
// The Collatz-Wielandt spectral-radius ratios are additionally recomputed
// with the shared exact 120-bit dyadic interval backend (exact_dyadic.rs);
// f64 values are exact dyadics, so products and row sums are exact and only
// the final division is rounded outward.  This removes f64 rounding from the
// final Perron certificate.
//
// Real breakup-event calibration evidence: the repository debris snapshots
// contain the surviving tracked >10 cm fragments of real catastrophic
// fragmentations (Fengyun-1C, Cosmos-2251, Iridium-33, Cosmos-1408).  The
// largest surviving tracked cloud (Fengyun-1C, 1,993 objects) is a data-backed
// lower bound on the yield of a catalog-scale catastrophic collision; it is
// reported and used as the main yield interval [1993, 3000].  The legacy
// declared [1000, 3000] yield interval is kept only in the sensitivity
// comparison envelope.
//
// Real object-size and cross-section data (main model):
// * data/catalog/gcat_sizes.csv is a pinned filter of Jonathan McDowell's
//   public GCAT satcat.tsv snapshot for the 14,577 catalog NORAD IDs; it
//   supplies Length, Diameter and Span (metres) and the GCAT '?' estimate
//   flags for every payload.  Each payload is modeled as a rectangular box
//   L x D x S whose mean projected area over isotropic directions is
//   A = (L*D + L*S + D*S)/2.  The hard-body diameter is the equivalent-area
//   diameter d_eq = 2*sqrt(A/pi).  Each dimension carries its own +/-10%
//   interval when unflagged and +/-20% when its GCAT flag is '?'.
// * data/catalog/satcat_rcs.csv is a pinned filter of CelesTrak SATCAT RCS
//   (median radar cross-section, m^2).  Debris RCS is converted to physical
//   characteristic length through the NASA Size Estimation Model
//   (data/catalog/nasa_sem_mie.csv, NASA-Handbook 8719.14 Table 4.4-4 /
//   NASA/TP-2019-28719 Table 3-6), scanning the documented SSN radar bands
//   from X-band 0.03 m to UHF 0.68 m, the +/-3 dB SEM RCS scatter (factor
//   0.5..2.0), and a +/-10% SEM calibration interval.  The 73 debris objects
//   without a published RCS use the measured debris range as a bounded
//   interval.
// * Each 25 km shell gets a mean pair collision cross-section computed from
//   the measured equivalent-diameter distribution of its payloads and debris,
//   with interval MASTER-8 shell population weights for the tracked objects
//   and the untracked remainder using the measured debris size distribution.
//   Missing-RCS debris are bounded by the measured debris range in their own
//   25 km shell when that shell has measured debris, otherwise by the global
//   measured debris range.  The main model uses this per-shell cross-section
//   and yield interval [1993, 3000]: 1993 is the observed lower bound from the
//   largest surviving tracked breakup cloud, 3000 is a declared upper cap.
// The legacy uniform [0.10, 0.40] m HBD envelope and global debris RCS IQR are
// retained only as sensitivity comparisons.
//
// Build: rustc -O --edition 2021 tools/kessler_equilibrium.rs -o build/kessler_equilibrium

mod interval;
use interval::{next_down as dn, next_up as up, Iv};
mod exact_dyadic;
use exact_dyadic::{Big, Dyadic, Round};
use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::fs;

const MU: f64 = 398600.4418; // km^3 / s^2
const SEC_PER_YEAR: f64 = 31_557_600.0;
const SHELL_STEP_KM: f64 = 25.0;
const SHELL_MIN_KM: f64 = 200.0;
const MAX_SHELLS: usize = 72;
const MAX_COLLAPSE_YEARS: usize = 20_000;
const DENSITY_REL_UNCERTAINTY: f64 = 0.02; // +/-2% MASTER-8 curve digitisation
const VELOCITY_REL_UNCERTAINTY: f64 = 0.01; // +/-1% TLE epoch/speed model
const YIELD_LO: f64 = 1000.0;
const YIELD_HI: f64 = 3000.0;
const DIAMETER_LO_M: f64 = 0.10;
const DIAMETER_HI_M: f64 = 0.40;
// NASA SEM RCS-to-characteristic-length calibration inputs.  SATCAT RCS is a
// Space Surveillance Network median RCS without a published single wavelength;
// the interval covers the documented SSN radar bands from X-band (Haystack,
// 10 GHz, 0.03 m) to UHF (Eglin AN/FPS-85, 442 MHz, 0.68 m).  The NASA SEM
// debris RCS scatter is +/-3 dB (factor 0.5..2.0 in RCS), and the empirical
// SEM curve itself is given a +/-10% model interval.
const RCS_WAVELENGTH_LO_M: f64 = 0.03;
const RCS_WAVELENGTH_HI_M: f64 = 0.68;
const RCS_SCATTER_LO: f64 = 0.5;
const RCS_SCATTER_HI: f64 = 2.0;
const SEM_MODEL_REL: f64 = 0.10;
const SEM_LAMBDA_BINS: usize = 128;
// GCAT dimension flags: '?' values are estimates good to about 20 percent
// (GCAT column documentation); unflagged values receive a +/-10 percent
// shape/characteristic-length model interval.
const GCAT_KNOWN_REL: f64 = 0.10;
const GCAT_GUESS_REL: f64 = 0.20;

fn pi_iv() -> Iv {
    Iv {
        lo: dn(PI),
        hi: up(PI),
    }
}

fn earth_radius_iv() -> Iv {
    Iv::from_decimal("6378.137").unwrap()
}

fn shell_volume_iv(alt_center: Iv) -> Result<Iv, String> {
    // 25 km shell centred on the MASTER-8 profile point: [alt-12.5, alt+12.5].
    let half = Iv::from_decimal("12.5")?;
    let r_lo = earth_radius_iv().add(alt_center).sub(half);
    let r_hi = earth_radius_iv().add(alt_center).add(half);
    if r_lo.lo <= 0.0 || !r_lo.ok() || !r_hi.ok() {
        return Err("invalid shell radius interval".into());
    }
    let rlo3 = r_lo.mul(r_lo).mul(r_lo);
    let rhi3 = r_hi.mul(r_hi).mul(r_hi);
    let diff = rhi3.sub(rlo3);
    let four = Iv::exact(4.0);
    let three = Iv::exact(3.0);
    let four_thirds = four.div(three);
    let vol = four_thirds.mul(pi_iv()).mul(diff);
    if !vol.ok() || vol.lo <= 0.0 {
        return Err("invalid shell volume interval".into());
    }
    Ok(vol)
}

#[derive(Clone, Debug)]
struct ProfilePoint {
    altitude_km: Iv,
    vrel_km_s: Iv,
    initial_population: Iv,
}

#[derive(Clone, Debug)]
struct Sat {
    satnum: String,
    alt_km: f64,
    vel_km_s: [f64; 3],
}

fn col_f64(line: &str, a: usize, b: usize, field: &str) -> Result<f64, String> {
    let s = line
        .get(a..b)
        .ok_or_else(|| format!("TLE short line for {field}"))?
        .trim();
    let v = s
        .parse::<f64>()
        .map_err(|_| format!("TLE malformed {field} field '{s}'"))?;
    if !v.is_finite() {
        return Err(format!("TLE non-finite {field} field '{s}'"));
    }
    Ok(v)
}

fn state_velocity(a: f64, e: f64, inc_deg: f64, raan_deg: f64, argp_deg: f64, m_deg: f64) -> [f64; 3] {
    let deg = PI / 180.0;
    let inc = inc_deg * deg;
    let raan = raan_deg * deg;
    let argp = argp_deg * deg;
    let m = m_deg * deg;
    let mut ea = m;
    for _ in 0..12 {
        let f = ea - e * ea.sin() - m;
        let fp = 1.0 - e * ea.cos();
        ea -= f / fp;
    }
    let p = a * (1.0 - e * e);
    let vf = (MU / p).sqrt();
    let vx_pf = -vf * ea.sin();
    let vy_pf = vf * (1.0 - e * e).sqrt() * ea.cos();
    let (cw, sw) = (argp.cos(), argp.sin());
    let (co, so) = (raan.cos(), raan.sin());
    let (ci, si) = (inc.cos(), inc.sin());
    let x1 = cw * vx_pf - sw * vy_pf;
    let y1 = sw * vx_pf + cw * vy_pf;
    let x2 = co * x1 - so * ci * y1;
    let y2 = so * x1 + co * ci * y1;
    let z2 = si * y1;
    [x2, y2, z2]
}

fn parse_tle_group(text: &str, out: &mut Vec<Sat>) -> Result<usize, String> {
    let lines: Vec<String> = text
        .replace('\r', "")
        .lines()
        .map(|s| s.to_string())
        .collect();
    let mut i = 0usize;
    let mut added = 0usize;
    while i + 1 < lines.len() {
        if lines[i].starts_with("1 ") && lines[i + 1].starts_with("2 ") {
            let l1 = &lines[i];
            let l2 = &lines[i + 1];
            if l1.len() < 63 || l2.len() < 63 {
                return Err("TLE short line in catalog".into());
            }
            let satnum = l1[2..7].trim().to_string();
            let inc_deg = col_f64(l2, 8, 16, "inclination")?;
            let ecc_digits = l2[26..33].trim();
            if ecc_digits.len() != 7 || !ecc_digits.bytes().all(|b| b.is_ascii_digit()) {
                return Err(format!("TLE malformed eccentricity field '{ecc_digits}'"));
            }
            let ecc = format!("0.{ecc_digits}")
                .parse::<f64>()
                .map_err(|_| format!("TLE malformed eccentricity field '{ecc_digits}'"))?;
            if !ecc.is_finite() {
                return Err(format!("TLE non-finite eccentricity field '{ecc_digits}'"));
            }
            let n_rev_day = col_f64(l2, 52, 63, "mean motion")?;
            let raan = col_f64(l2, 17, 25, "raan")?;
            let argp = col_f64(l2, 34, 42, "argument of perigee")?;
            let mean_anom = col_f64(l2, 43, 51, "mean anomaly")?;
            if n_rev_day > 0.0 && inc_deg >= 0.0 {
                let n_rad_s = n_rev_day * 2.0 * PI / 86400.0;
                let a = (MU / (n_rad_s * n_rad_s)).powf(1.0 / 3.0);
                let alt_km = a - 6378.137;
                let vel = state_velocity(a, ecc, inc_deg, raan, argp, mean_anom);
                if !vel.iter().all(|x| x.is_finite()) || !alt_km.is_finite() {
                    return Err(format!("TLE non-finite derived state for sat {satnum}"));
                }
                out.push(Sat {
                    satnum,
                    alt_km,
                    vel_km_s: vel,
                });
                added += 1;
            }
            i += 2;
        } else {
            i += 1;
        }
    }
    Ok(added)
}

fn load_catalog() -> Result<(Vec<Sat>, usize, usize), String> {
    let mut files: Vec<String> = Vec::new();
    for dir in ["data/catalog", "data/debris_catalog"] {
        let rd = fs::read_dir(dir).map_err(|e| format!("read_dir {dir}: {e}"))?;
        let mut names: Vec<String> = rd
            .flatten()
            .map(|e| e.path())
            .filter(|p| p.is_file())
            .filter(|p| {
                let n = p.file_name().and_then(|s| s.to_str()).unwrap_or("");
                n.ends_with(".tle") || n.ends_with(".txt")
            })
            .map(|p| p.to_string_lossy().to_string())
            .collect();
        names.sort();
        files.extend(names);
    }
    let mut seen: BTreeMap<String, Sat> = BTreeMap::new();
    let mut raw = 0usize;
    for path in &files {
        let text = fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
        let mut tmp = Vec::new();
        let n = parse_tle_group(&text, &mut tmp)?;
        raw += n;
        for s in tmp {
            seen.entry(s.satnum.clone()).or_insert(s);
        }
    }
    Ok((seen.into_values().collect(), raw, files.len()))
}

fn load_profile_full() -> Result<Vec<(Iv, Iv)>, String> {
    let path = "data/catalog/master8_2026_gt10cm_density.csv";
    let text = fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
    let lo_fac = Iv::from_decimal(&format!("{:.6}", 1.0 - DENSITY_REL_UNCERTAINTY))?;
    let hi_fac = Iv::from_decimal(&format!("{:.6}", 1.0 + DENSITY_REL_UNCERTAINTY))?;
    let fac = Iv::new(lo_fac.lo, hi_fac.hi);
    let mut out = Vec::new();
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with("altitude") {
            continue;
        }
        let mut it = line.split(',');
        let a = it.next().ok_or_else(|| format!("bad CSV row: {line}"))?.trim();
        let d = it.next().ok_or_else(|| format!("bad CSV row: {line}"))?.trim();
        let alt = Iv::from_decimal(a)?;
        let base = Iv::from_decimal(d)?;
        let dens = base.mul(fac);
        if !alt.ok() || !dens.ok() || dens.lo <= 0.0 {
            return Err(format!("invalid MASTER-8 row: {line}"));
        }
        out.push((alt, dens));
    }
    if out.len() != MAX_SHELLS {
        return Err(format!("expected {MAX_SHELLS} MASTER-8 profile points, got {}", out.len()));
    }
    Ok(out)
}

fn mean_speed_interval(shell: &[&Sat], h_mid: f64) -> Iv {
    let v: f64 = if shell.len() >= 2 {
        let cap = 256usize;
        let n = shell.len().min(cap);
        let stride = (shell.len() / n).max(1);
        let sample: Vec<&Sat> = (0..n).map(|k| shell[(k * stride) % shell.len()]).collect();
        let mut sum = 0.0;
        let mut pairs = 0usize;
        for i in 0..n {
            for j in (i + 1)..n {
                let a = sample[i].vel_km_s;
                let b = sample[j].vel_km_s;
                let dx = a[0] - b[0];
                let dy = a[1] - b[1];
                let dz = a[2] - b[2];
                sum += (dx * dx + dy * dy + dz * dz).sqrt();
                pairs += 1;
            }
        }
        if pairs > 0 {
            sum / pairs as f64
        } else {
            let vc = (MU / (6378.137 + h_mid)).sqrt();
            4.0 * vc / PI
        }
    } else {
        let vc = (MU / (6378.137 + h_mid)).sqrt();
        4.0 * vc / PI
    };
    if !v.is_finite() || v <= 0.0 {
                    return Iv::nan();
    }
    let lo_fac = Iv::from_decimal(&format!("{:.3}", 1.0 - VELOCITY_REL_UNCERTAINTY)).unwrap();
    let hi_fac = Iv::from_decimal(&format!("{:.3}", 1.0 + VELOCITY_REL_UNCERTAINTY)).unwrap();
    let fac = Iv::new(lo_fac.lo, hi_fac.hi);
    Iv::exact(v).mul(fac)
}

fn sigma_interval() -> Result<Iv, String> {
    let d_lo = Iv::from_decimal(&format!("{DIAMETER_LO_M:.2}"))?;
    let d_hi = Iv::from_decimal(&format!("{DIAMETER_HI_M:.2}"))?;
    let d = Iv::new(d_lo.lo, d_hi.hi);
    let sigma = pi_iv().mul(d).mul(d);
    if !sigma.ok() || sigma.lo <= 0.0 {
        return Err("invalid cross-section interval".into());
    }
    Ok(sigma)
}

#[derive(Clone, Debug)]
struct RcsRow {
    object_type: String,
    rcs_m2: Option<f64>,
    rcs_raw: Option<String>,
}

fn parse_satcat_rcs(text: &str) -> Result<(BTreeMap<String, RcsRow>, usize, usize), String> {
    const HEADER: &str = "norad_cat_id,object_type,rcs_m2,apogee_km,perigee_km";
    let normalized = text.replace('\r', "");
    let mut lines = normalized.lines();
    let head = lines
        .next()
        .ok_or_else(|| "SATCAT RCS CSV is empty".to_string())?
        .trim();
    if head != HEADER {
        return Err(format!("SATCAT RCS CSV bad header '{head}'"));
    }
    let mut map: BTreeMap<String, RcsRow> = BTreeMap::new();
    let mut rows = 0usize;
    let mut with_rcs = 0usize;
    for (ln, raw) in lines.enumerate() {
        let line = raw.trim();
        if line.is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        if f.len() != 5 {
            return Err(format!("SATCAT RCS CSV line {}: expected 5 fields", ln + 2));
        }
        let id = f[0].trim();
        if id.is_empty() || !id.bytes().all(|b| b.is_ascii_digit()) {
            return Err(format!("SATCAT RCS CSV line {}: bad NORAD id '{id}'", ln + 2));
        }
        let object_type = f[1].trim();
        if object_type.is_empty() || !object_type.bytes().all(|b| b.is_ascii_uppercase()) {
            return Err(format!(
                "SATCAT RCS CSV line {}: bad object type '{object_type}'",
                ln + 2
            ));
        }
        let rcs_s = f[2].trim();
        let rcs_m2 = if rcs_s.is_empty() {
            None
        } else {
            let v = rcs_s
                .parse::<f64>()
                .map_err(|_| format!("SATCAT RCS CSV line {}: malformed RCS '{rcs_s}'", ln + 2))?;
            if !v.is_finite() || v <= 0.0 {
                return Err(format!(
                    "SATCAT RCS CSV line {}: non-finite/non-positive RCS '{rcs_s}'",
                    ln + 2
                ));
            }
            with_rcs += 1;
            Some(v)
        };
        let rcs_raw = if rcs_s.is_empty() {
            None
        } else {
            Some(rcs_s.to_string())
        };
        for (col, name) in [(3usize, "apogee_km"), (4usize, "perigee_km")] {
            let s = f[col].trim();
            if !s.is_empty() {
                let v = s.parse::<f64>().map_err(|_| {
                    format!("SATCAT RCS CSV line {}: malformed {name} '{s}'", ln + 2)
                })?;
                if !v.is_finite() || v < 0.0 {
                    return Err(format!(
                        "SATCAT RCS CSV line {}: non-finite/negative {name} '{s}'",
                        ln + 2
                    ));
                }
            }
        }
        if map.contains_key(id) {
            return Err(format!("SATCAT RCS CSV duplicate NORAD id {id}"));
        }
        map.insert(
            id.to_string(),
            RcsRow {
                object_type: object_type.to_string(),
                rcs_m2,
                rcs_raw,
            },
        );
        rows += 1;
    }
    if rows == 0 || with_rcs == 0 {
        return Err("SATCAT RCS CSV has no rows/values".into());
    }
    Ok((map, rows, with_rcs))
}

fn validate_rcs_parser_selfcheck() -> Result<usize, String> {
    const OK: &str = "norad_cat_id,object_type,rcs_m2,apogee_km,perigee_km\n1,DEB,0.05,500,480\n2,PAY,,,\n";
    if parse_satcat_rcs(OK).is_err() {
        return Err("SATCAT parser rejected valid fixture".into());
    }
    let bad = [
        "",
        "norad_cat_id,object_type\n1,DEB\n",
        "norad_cat_id,object_type,rcs_m2,apogee_km,perigee_km\nX,DEB,0.05,,\n",
        "norad_cat_id,object_type,rcs_m2,apogee_km,perigee_km\n1,DEB,NaN,,\n",
        "norad_cat_id,object_type,rcs_m2,apogee_km,perigee_km\n1,DEB,-1,,\n",
        "norad_cat_id,object_type,rcs_m2,apogee_km,perigee_km\n1,DEB,0.05,,\n1,PAY,0.1,,\n",
    ];
    let mut rejected = 0usize;
    for case in bad {
        if parse_satcat_rcs(case).is_err() {
            rejected += 1;
        }
    }
    if rejected != bad.len() {
        return Err(format!(
            "SATCAT parser accepted {} invalid fixtures",
            bad.len() - rejected
        ));
    }
    Ok(rejected)
}

fn load_satcat_rcs() -> Result<(BTreeMap<String, RcsRow>, usize, usize), String> {
    let path = "data/catalog/satcat_rcs.csv";
    let text = fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
    parse_satcat_rcs(&text).map_err(|e| format!("{path}: {e}"))
}

#[derive(Clone, Debug)]
struct GcatRow {
    gcat_type: String,
    length: Iv,
    lflag: char,
    diameter: Iv,
    dflag: char,
    span: Iv,
    sflag: char,
}

fn parse_gcat_flag(s: &str) -> Result<char, String> {
    match s {
        "." => Ok('.'),
        "?" => Ok('?'),
        other => Err(format!("bad GCAT dimension flag '{other}' (expected '.' or '?')")),
    }
}

fn parse_gcat_size(s: &str, name: &str) -> Result<Iv, String> {
    if s.is_empty() {
        return Err(format!("empty GCAT {name}"));
    }
    let v = s
        .parse::<f64>()
        .map_err(|_| format!("malformed GCAT {name} '{s}'"))?;
    if !v.is_finite() || v < 0.0 {
        return Err(format!("non-finite/negative GCAT {name} '{s}'"));
    }
    Iv::from_decimal(s).map_err(|e| format!("GCAT {name} '{s}': {e}"))
}

fn parse_gcat_sizes(text: &str) -> Result<BTreeMap<String, GcatRow>, String> {
    const HEADER: &str =
        "norad_cat_id,gcat_type,length_m,length_flag,diameter_m,diameter_flag,span_m,span_flag";
    let normalized = text.replace('\r', "");
    let mut lines = normalized.lines();
    let head = lines
        .next()
        .ok_or_else(|| "GCAT sizes CSV is empty".to_string())?
        .trim();
    if head != HEADER {
        return Err(format!("GCAT sizes CSV bad header '{head}'"));
    }
    let mut map: BTreeMap<String, GcatRow> = BTreeMap::new();
    for (ln, raw) in lines.enumerate() {
        let line = raw.trim();
        if line.is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        if f.len() != 8 {
            return Err(format!("GCAT sizes CSV line {}: expected 8 fields", ln + 2));
        }
        let id = f[0].trim();
        if id.is_empty() || !id.bytes().all(|b| b.is_ascii_digit()) {
            return Err(format!("GCAT sizes CSV line {}: bad NORAD id '{id}'", ln + 2));
        }
        let gcat_type = f[1].trim();
        if gcat_type.is_empty()
            || !gcat_type
                .bytes()
                .all(|b| {
                    b.is_ascii_uppercase()
                        || b.is_ascii_lowercase()
                        || b.is_ascii_digit()
                        || b == b'-'
                        || b == b'+'
                })
        {
            return Err(format!(
                "GCAT sizes CSV line {}: bad GCAT type '{gcat_type}'",
                ln + 2
            ));
        }
        let length = parse_gcat_size(f[2].trim(), "length_m")
            .map_err(|e| format!("GCAT sizes CSV line {}: {e}", ln + 2))?;
        let lflag = parse_gcat_flag(f[3].trim())
            .map_err(|e| format!("GCAT sizes CSV line {}: {e}", ln + 2))?;
        let diameter = parse_gcat_size(f[4].trim(), "diameter_m")
            .map_err(|e| format!("GCAT sizes CSV line {}: {e}", ln + 2))?;
        let dflag = parse_gcat_flag(f[5].trim())
            .map_err(|e| format!("GCAT sizes CSV line {}: {e}", ln + 2))?;
        let span = parse_gcat_size(f[6].trim(), "span_m")
            .map_err(|e| format!("GCAT sizes CSV line {}: {e}", ln + 2))?;
        let sflag = parse_gcat_flag(f[7].trim())
            .map_err(|e| format!("GCAT sizes CSV line {}: {e}", ln + 2))?;
        if map.contains_key(id) {
            return Err(format!("GCAT sizes CSV duplicate NORAD id {id}"));
        }
        map.insert(
            id.to_string(),
            GcatRow {
                gcat_type: gcat_type.to_string(),
                length,
                lflag,
                diameter,
                dflag,
                span,
                sflag,
            },
        );
    }
    if map.is_empty() {
        return Err("GCAT sizes CSV has no rows".into());
    }
    Ok(map)
}

fn validate_gcat_parser_selfcheck() -> Result<usize, String> {
    const HEADER: &str =
        "norad_cat_id,gcat_type,length_m,length_flag,diameter_m,diameter_flag,span_m,span_flag\n";
    let ok = format!("{HEADER}1,P,3.0,.,2.0,.,8.0,?\n2,D,0.0,.,0.0,.,0.0,.\n");
    if parse_gcat_sizes(&ok).is_err() {
        return Err("GCAT parser rejected valid fixture".into());
    }
    let bad = [
        "".to_string(),
        "norad_cat_id,gcat_type\n1,P\n".to_string(),
        format!("{HEADER}X,P,3.0,.,2.0,.,8.0,.\n"),
        format!("{HEADER}1,P,NaN,.,2.0,.,8.0,.\n"),
        format!("{HEADER}1,P,-1.0,.,2.0,.,8.0,.\n"),
        format!("{HEADER}1,P,3.0,x,2.0,.,8.0,.\n"),
        format!("{HEADER}1,P,3.0,.,2.0,.,8.0,.\n1,D,0.0,.,0.0,.,0.0,.\n"),
    ];
    let mut rejected = 0usize;
    for case in &bad {
        if parse_gcat_sizes(case).is_err() {
            rejected += 1;
        }
    }
    if rejected != bad.len() {
        return Err(format!(
            "GCAT parser accepted {} invalid fixtures",
            bad.len() - rejected
        ));
    }
    Ok(rejected)
}

fn load_gcat_sizes() -> Result<BTreeMap<String, GcatRow>, String> {
    let path = "data/catalog/gcat_sizes.csv";
    let text = fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
    parse_gcat_sizes(&text).map_err(|e| format!("{path}: {e}"))
}

#[derive(Clone, Debug)]
struct SemTable {
    x: Vec<Iv>,
    z: Vec<Iv>,
}

fn parse_sem_table(text: &str) -> Result<SemTable, String> {
    let mut x = Vec::new();
    let mut z = Vec::new();
    let mut have_header = false;
    for (ln, raw) in text.replace('\r', "").lines().enumerate() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if !have_header {
            if line != "x_over_lambda,z_over_lambda2" {
                return Err(format!("NASA SEM CSV bad header '{line}'"));
            }
            have_header = true;
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        if f.len() != 2 {
            return Err(format!("NASA SEM CSV line {}: expected 2 fields", ln + 1));
        }
        let xv = Iv::from_decimal(f[0].trim())
            .map_err(|e| format!("NASA SEM CSV line {}: bad x: {e}", ln + 1))?;
        let zv = Iv::from_decimal(f[1].trim())
            .map_err(|e| format!("NASA SEM CSV line {}: bad z: {e}", ln + 1))?;
        if !xv.ok() || !zv.ok() || xv.lo <= 0.0 || zv.lo <= 0.0 {
            return Err(format!("NASA SEM CSV line {}: non-positive/non-finite point", ln + 1));
        }
        if let Some(prev_z) = z.last() {
            let pz: &Iv = prev_z;
            if zv.lo <= pz.hi {
                return Err(format!("NASA SEM CSV line {}: z not strictly increasing", ln + 1));
            }
            let prev_x: &Iv = x.last().unwrap();
            if xv.lo <= prev_x.hi {
                return Err(format!("NASA SEM CSV line {}: x not strictly increasing", ln + 1));
            }
        }
        x.push(xv);
        z.push(zv);
    }
    if !have_header || x.len() != 23 {
        return Err(format!(
            "NASA SEM CSV expected 23 Mie points, got {} (header={have_header})",
            x.len()
        ));
    }
    Ok(SemTable { x, z })
}

fn validate_sem_parser_selfcheck() -> Result<usize, String> {
    let header = "x_over_lambda,z_over_lambda2\n";
    let body: String = (1..=23)
        .map(|i| format!("{:.5},{:.6}\n", 0.1 + 0.05 * i as f64, 0.001 * 1.15_f64.powi(i)))
        .collect();
    let ok = format!("{header}{body}");
    if parse_sem_table(&ok).is_err() {
        return Err("NASA SEM parser rejected valid fixture".into());
    }
    let mut bad: Vec<String> = Vec::new();
    bad.push(String::new());
    bad.push(format!("wrong,header\n{body}"));
    bad.push(format!("{header}{}", &body[..body.len() / 2]));
    bad.push(format!("{header}NaN,0.001\n"));
    bad.push(format!("{header}0.1,0.0\n"));
    bad.push(format!("{header}0.2,0.1\n{header}0.1,0.2\n{body}"));
    let mut rejected = 0usize;
    for case in &bad {
        if parse_sem_table(case).is_err() {
            rejected += 1;
        }
    }
    if rejected != bad.len() {
        return Err(format!(
            "NASA SEM parser accepted {} invalid fixtures",
            bad.len() - rejected
        ));
    }
    Ok(rejected)
}

fn load_sem_table() -> Result<SemTable, String> {
    let path = "data/catalog/nasa_sem_mie.csv";
    let text = fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
    parse_sem_table(&text).map_err(|e| format!("{path}: {e}"))
}

fn iv_ln(x: Iv) -> Iv {
    if !x.ok() || x.lo <= 0.0 {
        return Iv::nan();
    }
    Iv::new(dn(x.lo.ln()), up(x.hi.ln()))
}

fn iv_exp(x: Iv) -> Iv {
    if !x.ok() {
        return Iv::nan();
    }
    Iv::new(dn(x.lo.exp()), up(x.hi.exp()))
}

fn sem_x_scalar(z: Iv, sem: &SemTable) -> Result<Iv, String> {
    if !z.ok() || z.lo <= 0.0 {
        return Err("NASA SEM non-positive z".into());
    }
    let n = sem.z.len();
    // Below the first Mie table point use the NASA Rayleigh branch;
    // above the last point use the NASA optical branch.
    if z.mid() < sem.z[0].mid() {
        let pi5 = pi_iv()
            .mul(pi_iv())
            .mul(pi_iv())
            .mul(pi_iv())
            .mul(pi_iv());
        let denom = pi5.scale(9.0);
        let q = z.scale(4.0).div(denom);
        if !q.ok() || q.lo <= 0.0 {
            return Err("invalid NASA SEM Rayleigh branch".into());
        }
        return Ok(iv_exp(iv_ln(q).div(Iv::exact(6.0))));
    }
    if z.mid() > sem.z[n - 1].mid() {
        let q = z.scale(4.0).div(pi_iv());
        if !q.ok() || q.lo <= 0.0 {
            return Err("invalid NASA SEM optical branch".into());
        }
        return Ok(q.sqrt());
    }
    let mut i = 0usize;
    while i + 1 < n && z.mid() > sem.z[i + 1].mid() {
        i += 1;
    }
    if i + 1 >= n {
        i = n - 2;
    }
    let z0 = iv_ln(sem.z[i]);
    let z1 = iv_ln(sem.z[i + 1]);
    let x0 = iv_ln(sem.x[i]);
    let x1 = iv_ln(sem.x[i + 1]);
    let t = iv_ln(z).sub(z0).div(z1.sub(z0));
    let lx = x0.add(t.mul(x1.sub(x0)));
    let out = iv_exp(lx);
    if !out.ok() || out.lo <= 0.0 {
        return Err("invalid NASA SEM interpolation".into());
    }
    Ok(out)
}

fn sem_x_interval(zlo: f64, zhi: f64, sem: &SemTable) -> Result<Iv, String> {
    if !(zlo > 0.0 && zhi >= zlo && zhi.is_finite()) {
        return Err(format!("invalid NASA SEM z interval [{zlo}, {zhi}]"));
    }
    // x(z) is strictly increasing on the NASA SEM curve, so evaluate the two
    // endpoints with outward-rounded log interpolation.
    let lo = sem_x_scalar(Iv::exact(zlo), sem)?;
    let hi = sem_x_scalar(Iv::exact(zhi), sem)?;
    Ok(Iv::new(dn(lo.lo), up(hi.hi)))
}

// Convert one SATCAT median RCS (m^2) to a physical characteristic-length
// interval (m) with the NASA SEM: scan the documented SSN radar wavelength
// range with interval subdivision, include +/-3 dB RCS scatter, and apply the
// SEM +/-10% calibration interval.
fn sem_diameter_interval(rcs_raw: &str, sem: &SemTable) -> Result<Iv, String> {
    let rcs = Iv::from_decimal(rcs_raw)?;
    if !rcs.ok() || rcs.lo <= 0.0 {
        return Err(format!("invalid RCS '{rcs_raw}'"));
    }
    let scatter = Iv::new(
        Iv::from_decimal(&format!("{RCS_SCATTER_LO:.3}"))?.lo,
        Iv::from_decimal(&format!("{RCS_SCATTER_HI:.3}"))?.hi,
    );
    let rcs_iv = rcs.mul(scatter);
    let lam_lo = Iv::from_decimal(&format!("{RCS_WAVELENGTH_LO_M:.3}"))?;
    let lam_hi = Iv::from_decimal(&format!("{RCS_WAVELENGTH_HI_M:.3}"))?;
    let ratio = (lam_hi.hi / lam_lo.lo).powf(1.0 / SEM_LAMBDA_BINS as f64);
    let mut bounds: Vec<f64> = Vec::with_capacity(SEM_LAMBDA_BINS + 1);
    let mut lam = lam_lo.lo;
    for k in 0..=SEM_LAMBDA_BINS {
        if k == SEM_LAMBDA_BINS {
            bounds.push(lam_hi.hi);
        } else {
            bounds.push(lam);
        }
        lam *= ratio;
    }
    for k in 1..=SEM_LAMBDA_BINS {
        if !(bounds[k] > bounds[k - 1]) {
            return Err("non-increasing SEM wavelength grid".into());
        }
    }
    let mut dmin = f64::INFINITY;
    let mut dmax = f64::NEG_INFINITY;
    for k in 0..SEM_LAMBDA_BINS {
        let la = Iv::new(dn(bounds[k]), up(bounds[k]));
        let lb = Iv::new(dn(bounds[k + 1]), up(bounds[k + 1]));
        let l2a = la.mul(la);
        let l2b = lb.mul(lb);
        let zlo = rcs_iv.lo / l2b.hi;
        let zhi = rcs_iv.hi / l2a.lo;
        let x = sem_x_interval(zlo, zhi, sem)?;
        let lam_iv = Iv::new(la.lo, lb.hi);
        let d = lam_iv.mul(x);
        if !d.ok() || d.lo <= 0.0 {
            return Err("invalid NASA SEM diameter interval".into());
        }
        if d.lo < dmin {
            dmin = d.lo;
        }
        if d.hi > dmax {
            dmax = d.hi;
        }
    }
    let model = Iv::new(
        Iv::from_decimal(&format!("{:.3}", 1.0 - SEM_MODEL_REL))?.lo,
        Iv::from_decimal(&format!("{:.3}", 1.0 + SEM_MODEL_REL))?.hi,
    );
    let out = Iv::new(dn(dmin), up(dmax)).mul(model);
    if !out.ok() || out.lo <= 0.0 {
        return Err("invalid NASA SEM model diameter".into());
    }
    Ok(out)
}

fn gcat_scaled_dimension(v: Iv, flag: char) -> Result<Iv, String> {
    let rel = if flag == '?' {
        GCAT_GUESS_REL
    } else {
        GCAT_KNOWN_REL
    };
    let fac = Iv::new(
        Iv::from_decimal(&format!("{:.3}", 1.0 - rel))?.lo,
        Iv::from_decimal(&format!("{:.3}", 1.0 + rel))?.hi,
    );
    let out = v.mul(fac);
    if !out.ok() || out.lo <= 0.0 || !out.hi.is_finite() {
        return Err("invalid GCAT dimension interval".into());
    }
    Ok(out)
}

// Equivalent-area hard-body diameter for a payload box L x D x S.  The mean
// projected area over isotropic directions is (L*D + L*S + D*S)/2, so
// d_eq = 2*sqrt(A/pi).  Each dimension uses its own GCAT flag uncertainty.
fn gcat_equivalent_diameter(row: &GcatRow) -> Result<Iv, String> {
    if !(row.length.lo > 0.0 && row.diameter.lo > 0.0 && row.span.lo > 0.0) {
        return Err(format!(
            "GCAT payload {} has missing/zero dimensions",
            row.gcat_type
        ));
    }
    let l = gcat_scaled_dimension(row.length, row.lflag)?;
    let d = gcat_scaled_dimension(row.diameter, row.dflag)?;
    let s = gcat_scaled_dimension(row.span, row.sflag)?;
    let area = l.mul(d).add(l.mul(s)).add(d.mul(s)).div(Iv::exact(2.0));
    if !area.ok() || area.lo <= 0.0 || !area.hi.is_finite() {
        return Err("invalid GCAT projected area interval".into());
    }
    let out = area.div(pi_iv()).sqrt().scale(2.0);
    if !out.ok() || out.lo <= 0.0 || !out.hi.is_finite() {
        return Err("invalid GCAT equivalent diameter interval".into());
    }
    Ok(out)
}

#[derive(Clone, Debug)]
struct RcsEvidence {
    rows: usize,
    with_rcs: usize,
    matched: usize,
    debris_total: usize,
    debris_with_rcs: usize,
    payload_total: usize,
    payload_with_rcs: usize,
    debris_q: [f64; 5],
    payload_median: f64,
    pair_lo: f64,
    pair_hi: f64,
    pair_count: usize,
    hbd_scenario: Iv,
    sigma_scenario: Iv,
}

fn quantile(sorted: &[f64], p: f64) -> f64 {
    if sorted.is_empty() {
        return f64::NAN;
    }
    let idx = ((sorted.len() - 1) as f64 * p).floor() as usize;
    sorted[idx.min(sorted.len() - 1)]
}

fn rcs_evidence(
    catalog: &[Sat],
    satcat: &BTreeMap<String, RcsRow>,
    rows: usize,
    with_rcs: usize,
) -> Result<RcsEvidence, String> {
    let mut matched = 0usize;
    for s in catalog {
        if satcat.contains_key(&s.satnum) {
            matched += 1;
        } else {
            return Err(format!("SATCAT RCS CSV missing catalog object {}", s.satnum));
        }
    }
    if matched != catalog.len() || rows != satcat.len() {
        return Err("SATCAT RCS CSV does not match the catalog object set".into());
    }
    let mut debris_d: Vec<f64> = Vec::new();
    let mut payload_d: Vec<f64> = Vec::new();
    let mut debris_total = 0usize;
    let mut payload_total = 0usize;
    for r in satcat.values() {
        match r.object_type.as_str() {
            "DEB" => {
                debris_total += 1;
                if let Some(a) = r.rcs_m2 {
                    debris_d.push(2.0 * (a / PI).sqrt());
                }
            }
            "PAY" => {
                payload_total += 1;
                if let Some(a) = r.rcs_m2 {
                    payload_d.push(2.0 * (a / PI).sqrt());
                }
            }
            _ => {}
        }
    }
    if debris_d.len() < 100 {
        return Err("too few measured debris RCS values for evidence".into());
    }
    debris_d.sort_by(|a, b| a.partial_cmp(b).unwrap());
    payload_d.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let dq = [
        quantile(&debris_d, 0.05),
        quantile(&debris_d, 0.25),
        quantile(&debris_d, 0.50),
        quantile(&debris_d, 0.75),
        quantile(&debris_d, 0.95),
    ];
    let payload_median = if payload_d.is_empty() {
        f64::NAN
    } else {
        quantile(&payload_d, 0.50)
    };
    // All unordered pairwise sums of measured debris RCS-equivalent diameters.
    let n = debris_d.len();
    let mut pairs: Vec<f64> = Vec::with_capacity(n * (n + 1) / 2);
    for i in 0..n {
        let di = debris_d[i];
        for j in i..n {
            pairs.push(di + debris_d[j]);
        }
    }
    pairs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    if pairs.iter().any(|x| !x.is_finite()) {
        return Err("non-finite pairwise RCS diameter sum".into());
    }
    let pair_q25 = quantile(&pairs, 0.25);
    let pair_q75 = quantile(&pairs, 0.75);
    if !(pair_q25 > 0.0 && pair_q25 <= pair_q75 && pair_q75.is_finite()) {
        return Err("invalid pairwise RCS diameter quantiles".into());
    }
    // Legacy global RCS sensitivity bracket: the collision hard-body
    // diameter for two objects is the sum of their radii, i.e. half the sum
    // of equivalent-area diameters; sigma = pi * hbd^2 = pi/4 * pair^2.
    let hbd_scenario = Iv::new(
        dn(0.5 * pair_q25 * (1.0 - 1e-9)),
        up(0.5 * pair_q75 * (1.0 + 1e-9)),
    );
    let sigma_scenario = pi_iv().mul(hbd_scenario).mul(hbd_scenario);
    if !hbd_scenario.ok() || !sigma_scenario.ok() || sigma_scenario.lo <= 0.0 {
        return Err("invalid RCS HBD scenario interval".into());
    }
    Ok(RcsEvidence {
        rows,
        with_rcs,
        matched,
        debris_total,
        debris_with_rcs: debris_d.len(),
        payload_total,
        payload_with_rcs: payload_d.len(),
        debris_q: dq,
        payload_median,
        pair_lo: pair_q25,
        pair_hi: pair_q75,
        pair_count: pairs.len(),
        hbd_scenario,
        sigma_scenario,
    })
}

fn build_profile(catalog: &[Sat]) -> Result<(Vec<ProfilePoint>, usize, usize), String> {
    let prof = load_profile_full()?;
    let mut bins: Vec<Vec<&Sat>> = vec![Vec::new(); prof.len()];
    let mut in_shell = 0usize;
    for s in catalog {
        if s.alt_km >= SHELL_MIN_KM && s.alt_km < SHELL_MIN_KM + SHELL_STEP_KM * prof.len() as f64 {
            let idx = ((s.alt_km - SHELL_MIN_KM) / SHELL_STEP_KM).floor() as usize;
            if idx < bins.len() {
                bins[idx].push(s);
                in_shell += 1;
            }
        }
    }
    let mut out = Vec::with_capacity(prof.len());
    for (i, (alt, dens)) in prof.iter().enumerate() {
        let alt_mid = alt.mid();
        let vrel = mean_speed_interval(&bins[i], alt_mid);
        if !vrel.ok() || vrel.lo <= 0.0 {
            return Err(format!("invalid relative speed interval in shell {i}"));
        }
        let vol = shell_volume_iv(*alt)?;
        let n0 = (*dens).mul(vol);
        if !n0.ok() || n0.lo <= 0.0 {
            return Err(format!("invalid initial population in shell {i}"));
        }
        out.push(ProfilePoint {
            altitude_km: *alt,
            vrel_km_s: vrel,
            initial_population: n0,
        });
    }
    Ok((out, in_shell, bins.len()))
}

// Shared quadratic-map collision coefficients.
//
// Per-shell measured collision cross-section sigma_j, relative speed v_j and
// shell volume V_j define the per-object collision rate per year
//   lambda_j = (n_j / V_j) * sigma_j * v_j * year * 1e-6
// with SI conversion (km^-3 -> m^-3, km/s -> m/s).  Total collisions per year
// in shell j are 0.5 * c_j * n_j^2, where c_j = sigma_j*v_j*year*1e-6/V_j.
// Each collision removes two objects (loss c_j*n_j^2) and produces yield Y
// fragments, distributed 0.70 to the source shell and 0.15 to each neighbour
// (0.85 at the two boundary shells).  The yearly map is therefore quadratic
// in the shell populations, not a fixed linear transport matrix:
//   n_i' = n_i + q_self_i n_i^2 + q_adj_{i-1} n_{i-1}^2 + q_adj_{i+1} n_{i+1}^2.
fn build_collision_q(
    prof: &[ProfilePoint],
    sigmas: &[Iv],
    yield_iv: Iv,
) -> Result<(Vec<Iv>, Vec<Iv>), String> {
    if sigmas.len() != prof.len() {
        return Err(format!(
            "per-shell sigma length {} != profile length {}",
            sigmas.len(),
            prof.len()
        ));
    }
    if !yield_iv.ok() || yield_iv.lo < 0.0 {
        return Err("invalid nonlinear yield interval".into());
    }
    let n = prof.len();
    let year = Iv::exact(SEC_PER_YEAR);
    let km3_to_m3 = Iv::from_decimal("1e-9")?;
    let m_per_km = Iv::exact(1000.0);
    let w_same = Iv::from_decimal("0.70")?;
    let w_edge = Iv::from_decimal("0.85")?;
    let w_adj = Iv::from_decimal("0.15")?;
    let half = Iv::exact(0.5);
    let mut q_self = Vec::with_capacity(n);
    let mut q_adj = Vec::with_capacity(n);
    for j in 0..n {
        let vol = shell_volume_iv(prof[j].altitude_km)?;
        if !vol.ok() || vol.lo <= 0.0 {
            return Err(format!("invalid nonlinear shell volume in shell {j}"));
        }
        let c = sigmas[j]
            .mul(prof[j].vrel_km_s)
            .mul(m_per_km)
            .mul(km3_to_m3)
            .mul(year)
            .div(vol);
        if !c.ok() || c.lo <= 0.0 {
            return Err(format!("invalid nonlinear rate coefficient in shell {j}: {c:?}"));
        }
        let ws = if j == 0 || j + 1 == n { w_edge } else { w_same };
        let factor = yield_iv.mul(ws).mul(half).sub(Iv::one());
        let qs = c.mul(factor);
        let qa = c.mul(yield_iv).mul(w_adj).mul(half);
        if !qs.ok() || !qs.hi.is_finite() || !qa.ok() || qa.lo < 0.0 || !qa.hi.is_finite() {
            return Err(format!(
                "invalid fragmentation coefficients in shell {j}: q_self={qs:?} q_adj={qa:?}"
            ));
        }
        q_self.push(qs);
        q_adj.push(qa);
    }
    Ok((q_self, q_adj))
}

// True tangent linearization (Jacobian) of the quadratic shell map at the
// initial population n0:  d n'_i / d n_j = delta_ij + 2 q_self_i n0_i on the
// diagonal, with 2 q_adj_j n0_j on the two adjacent rows of column j.  The
// matrix is nonnegative for the calibrated yields; nonnegative entries are
// verified here so the Perron-Frobenius certificate applies.
fn build_tangent_jacobian(
    prof: &[ProfilePoint],
    sigmas: &[Iv],
    yield_iv: Iv,
    n0: &[Iv],
) -> Result<Vec<Vec<Iv>>, String> {
    let (q_self, q_adj) = build_collision_q(prof, sigmas, yield_iv)?;
    let m = n0.len();
    if q_self.len() != m || q_adj.len() != m {
        return Err("tangent Jacobian shell dimension mismatch".into());
    }
    let two = Iv::exact(2.0);
    let mut jac = vec![vec![Iv::zero(); m]; m];
    for k in 0..m {
        if !n0[k].ok() || n0[k].lo < 0.0 {
            return Err(format!("invalid initial population in tangent column {k}"));
        }
        jac[k][k] = Iv::one().add(two.mul(q_self[k]).mul(n0[k]));
        let off = two.mul(q_adj[k]).mul(n0[k]);
        if k > 0 {
            jac[k - 1][k] = jac[k - 1][k].add(off);
        }
        if k + 1 < m {
            jac[k + 1][k] = jac[k + 1][k].add(off);
        }
    }
    for i in 0..m {
        for j in 0..m {
            let e = jac[i][j];
            if !e.ok() || e.lo < 0.0 {
                return Err(format!("nonnegative tangent Jacobian required at ({i},{j}): {e:?}"));
            }
        }
    }
    Ok(jac)
}

// Fully nonlinear quadratic shell-fragmentation map.
// For the calibrated yield interval Y >= 1993, q_self_i and q_adj_j are
// strictly positive, so the map is coordinatewise nondecreasing on the
// nonnegative orthant.  This makes endpoint interval iteration monotone and
// gives rigorous lower/upper population bounds for every coefficient and
// initial population in the declared uncertainty boxes.
fn build_nonlinear_q(
    prof: &[ProfilePoint],
    sigmas: &[Iv],
    yield_iv: Iv,
) -> Result<(Vec<Iv>, Vec<Iv>), String> {
    let (q_self, q_adj) = build_collision_q(prof, sigmas, yield_iv)?;
    for j in 0..q_self.len() {
        if q_self[j].lo <= 0.0 || q_adj[j].lo <= 0.0 {
            return Err(format!(
                "nonlinear fragmentation map is not coordinatewise monotone in shell {j}: q_self={:?} q_adj={:?}",
                q_self[j], q_adj[j]
            ));
        }
    }
    Ok((q_self, q_adj))
}

fn nonlinear_step(q_self: &[Iv], q_adj: &[Iv], n: &[Iv]) -> Result<Vec<Iv>, String> {
    let m = n.len();
    if q_self.len() != m || q_adj.len() != m {
        return Err("nonlinear shell dimension mismatch".into());
    }
    let mut out = n.to_vec();
    for j in 0..m {
        let sq = n[j].mul(n[j]);
        out[j] = out[j].add(q_self[j].mul(sq));
        if j > 0 {
            out[j - 1] = out[j - 1].add(q_adj[j].mul(sq));
        }
        if j + 1 < m {
            out[j + 1] = out[j + 1].add(q_adj[j].mul(sq));
        }
    }
    for (i, v) in out.iter().enumerate() {
        if !v.ok() || v.lo < 0.0 || !v.hi.is_finite() {
            return Err(format!("nonlinear population invalid/overflow in shell {i}: {v:?}"));
        }
    }
    Ok(out)
}

fn nonlinear_collapse_bracket(
    q_self: &[Iv],
    q_adj: &[Iv],
    n0: &[Iv],
    threshold: f64,
) -> Result<(usize, usize, Vec<(usize, f64, f64)>), String> {
    let mut n = n0.to_vec();
    let mut below_year = 0usize;
    let mut checkpoints = Vec::new();
    for t in 1..=MAX_COLLAPSE_YEARS {
        n = nonlinear_step(&q_self, &q_adj, &n)?;
        let total = total_population(&n)?;
        if total.hi < threshold {
            below_year = t;
        }
        if total.lo > threshold {
            if t < below_year {
                return Err("non-monotone nonlinear collapse bracket".into());
            }
            return Ok((below_year, t, checkpoints));
        }
        if [1usize, 2, 3, 5].contains(&t) {
            checkpoints.push((t, total.lo, total.hi));
        }
    }
    Err(format!(
        "nonlinear collapse threshold not certified within {MAX_COLLAPSE_YEARS} years"
    ))
}

// Positive Perron vector approximation for a nonnegative point matrix via
// power iteration (used only to choose the positive Collatz-Wielandt test
// vector; the final bounds are evaluated with outward-rounded intervals).
fn power_vector(mat: &[Vec<f64>]) -> Result<Vec<f64>, String> {
    let n = mat.len();
    if n == 0 {
        return Err("empty power matrix".into());
    }
    // Standard positive power iteration.  The vector is only a test vector for
    // Collatz-Wielandt; every reported ratio is evaluated with outward-rounded
    // interval arithmetic.  Starting from all ones keeps every component
    // strictly positive without a tiny sentinel.
    let mut v = vec![1.0 / n as f64; n];
    let mut lambda = 1.0f64;
    for it in 0..20000usize {
        let mut next = vec![0.0f64; n];
        for i in 0..n {
            let mut s = 0.0f64;
            for j in 0..n {
                let a = mat[i][j];
                if !a.is_finite() || a < 0.0 {
                    return Err("power vector: invalid nonnegative matrix entry".into());
                }
                s += a * v[j];
            }
            if !s.is_finite() || s < 0.0 {
                return Err("power vector: invalid product component".into());
            }
            next[i] = s;
        }
        let total: f64 = next.iter().sum();
        if !total.is_finite() || total <= 0.0 {
            return Err("power vector failed: nonpositive total".into());
        }
        lambda = total;
        let mut mx_change = 0.0f64;
        for i in 0..n {
            let vn = next[i] / total;
            let ch = (vn - v[i]).abs();
            if ch > mx_change {
                mx_change = ch;
            }
            next[i] = vn;
        }
        v = next;
        if mx_change < 1e-14 && it > 20 {
            break;
        }
    }
    if !lambda.is_finite() || lambda <= 0.0 {
        return Err("power vector failed: invalid eigenvalue scale".into());
    }
    if v.iter().any(|x| !x.is_finite() || *x <= 0.0) {
        return Err("power vector failed: non-positive/non-finite component".into());
    }
    Ok(v)
}

// Collatz-Wielandt bounds for the Perron-Frobenius spectral radius of the
// nonnegative interval matrix P.  Let P_lo and P_hi be the entrywise lower and
// upper endpoint matrices.  Every A in [P] satisfies P_lo <= A <= P_hi
// entrywise, so by monotonicity of the Perron root:
//     rho(P_lo) <= rho(A) <= rho(P_hi).
// For positive vectors v_lo and v_hi obtained by power iteration on P_lo and
// P_hi, respectively, Collatz-Wielandt gives
//     min_i (P_lo v_lo)_i/(v_lo)_i <= rho(P_lo),
//     max_i (P_hi v_hi)_i/(v_hi)_i >= rho(P_hi).
// Each ratio is evaluated with outward-rounded interval arithmetic, so the
// reported bracket contains rho(A) for every matrix A in the interval family.
fn endpoint_matrices(p: &[Vec<Iv>]) -> Result<(Vec<Vec<f64>>, Vec<Vec<f64>>), String> {
    let n = p.len();
    for i in 0..n {
        for j in 0..n {
            let e = p[i][j];
            if !e.ok() || e.lo < 0.0 {
                return Err(format!("nonnegative interval matrix required at ({i},{j})"));
            }
        }
    }
    let p_lo: Vec<Vec<f64>> = p.iter().map(|r| r.iter().map(|e| e.lo).collect()).collect();
    let p_hi: Vec<Vec<f64>> = p.iter().map(|r| r.iter().map(|e| e.hi).collect()).collect();
    Ok((p_lo, p_hi))
}

// Convert a finite f64 to an exact dyadic value (f64 is a dyadic rational).
fn f64_to_dyadic(x: f64) -> Result<Dyadic, String> {
    if !x.is_finite() {
        return Err(format!("non-finite f64 in exact dyadic conversion: {x}"));
    }
    if x == 0.0 {
        return Ok(Dyadic::zero());
    }
    let bits = x.to_bits();
    let neg = (bits >> 63) != 0;
    let exp_bits = ((bits >> 52) & 0x7ff) as i32;
    let frac = bits & ((1u64 << 52) - 1);
    let (mant, exp) = if exp_bits == 0 {
        (frac as i128, -1022 - 52)
    } else {
        (((1u64 << 52) | frac) as i128, exp_bits - 1023 - 52)
    };
    let signed = if neg { -mant } else { mant };
    Ok(Dyadic::from_big(Big::from_i128(signed), exp))
}

// Largest f64 not above the exact dyadic value.
fn dyadic_to_f64_down(x: &Dyadic) -> f64 {
    let y = x.to_f64();
    if !y.is_finite() {
        return y;
    }
    let yd = f64_to_dyadic(y).unwrap();
    if yd.cmp_val(x) == Ordering::Greater {
        dn(y)
    } else {
        y
    }
}

// Smallest f64 not below the exact dyadic value.
fn dyadic_to_f64_up(x: &Dyadic) -> f64 {
    let y = x.to_f64();
    if !y.is_finite() {
        return y;
    }
    let yd = f64_to_dyadic(y).unwrap();
    if yd.cmp_val(x) == Ordering::Less {
        up(y)
    } else {
        y
    }
}

// Exact 120-bit dyadic cross-check of the Collatz-Wielandt ratios.
//
// The matrix endpoints and test-vector entries are exact f64 values, so they
// convert to exact dyadics with no rounding.  Every product and row sum is
// exact; only the final ratio is rounded outward to 120 significant bits.
// This removes f64 rounding from the final spectral-radius certificate.
fn exact_collatz_bounds(
    p_lo: &[Vec<f64>],
    p_hi: &[Vec<f64>],
    v_lo: &[f64],
    v_hi: &[f64],
) -> Result<(Dyadic, Dyadic), String> {
    let n = p_lo.len();
    if n == 0 || p_hi.len() != n || v_lo.len() != n || v_hi.len() != n {
        return Err("exact Collatz dimension mismatch".into());
    }
    // lower bound: min_i (P_lo v_lo)_i / v_lo_i, each ratio rounded down
    let mut rho_lo: Option<Dyadic> = None;
    for i in 0..n {
        let mut row = Dyadic::zero();
        for j in 0..n {
            let a = f64_to_dyadic(p_lo[i][j])?;
            let v = f64_to_dyadic(v_lo[j])?;
            if a.is_neg() || v.is_neg() {
                return Err(format!("negative exact Collatz lower entry ({i},{j})"));
            }
            row = row.add_exact(&a.mul_exact(&v));
        }
        let vi = f64_to_dyadic(v_lo[i])?;
        if vi.is_zero() || vi.is_neg() {
            return Err(format!("invalid exact lower test vector at {i}"));
        }
        let ratio = row.div_by(&vi, Round::Down);
        rho_lo = Some(match rho_lo {
            None => ratio,
            Some(cur) => {
                if ratio.cmp_val(&cur) == Ordering::Less {
                    ratio
                } else {
                    cur
                }
            }
        });
    }
    // upper bound: max_i (P_hi v_hi)_i / v_hi_i, each ratio rounded up
    let mut rho_hi: Option<Dyadic> = None;
    for i in 0..n {
        let mut row = Dyadic::zero();
        for j in 0..n {
            let a = f64_to_dyadic(p_hi[i][j])?;
            let v = f64_to_dyadic(v_hi[j])?;
            if a.is_neg() || v.is_neg() {
                return Err(format!("negative exact Collatz upper entry ({i},{j})"));
            }
            row = row.add_exact(&a.mul_exact(&v));
        }
        let vi = f64_to_dyadic(v_hi[i])?;
        if vi.is_zero() || vi.is_neg() {
            return Err(format!("invalid exact upper test vector at {i}"));
        }
        let ratio = row.div_by(&vi, Round::Up);
        rho_hi = Some(match rho_hi {
            None => ratio,
            Some(cur) => {
                if ratio.cmp_val(&cur) == Ordering::Greater {
                    ratio
                } else {
                    cur
                }
            }
        });
    }
    let lo = rho_lo.ok_or_else(|| "empty exact lower Collatz bound".to_string())?;
    let hi = rho_hi.ok_or_else(|| "empty exact upper Collatz bound".to_string())?;
    if lo.cmp_val(&hi) == Ordering::Greater {
        return Err("exact Collatz bound inverted".into());
    }
    Ok((lo, hi))
}

// Valid lower bound on rho(P_lo): for a nonnegative matrix, rho is monotone in
// the entries, so rho(P_lo) >= rho(P_lo[S,S]) for every principal submatrix S,
// and rho(P_lo[S,S]) >= min row sum of that block.  This supplies a strong
// lower bound for localized growth peaks where the full Perron right vector
// has very small remote-shell tails.
fn principal_block_lower(p_lo: &[Vec<f64>]) -> Result<f64, String> {
    let n = p_lo.len();
    if n == 0 {
        return Err("empty principal block matrix".into());
    }
    let mut best: Option<Dyadic> = None;
    for bs in 1..=4usize {
        if bs > n {
            continue;
        }
        for s in 0..=n - bs {
            let mut min_row: Option<Dyadic> = None;
            for i in s..s + bs {
                let mut sum = Dyadic::zero();
                for j in s..s + bs {
                    let a = p_lo[i][j];
                    if !a.is_finite() || a < 0.0 {
                        return Err("principal block: invalid nonnegative entry".into());
                    }
                    let ad = f64_to_dyadic(a)?;
                    sum = sum.add_exact(&ad);
                }
                let better = match &min_row {
                    None => true,
                    Some(cur) => sum.cmp_val(cur) == Ordering::Less,
                };
                if better {
                    min_row = Some(sum);
                }
            }
            if let Some(mrow) = min_row {
                let better = match &best {
                    None => true,
                    Some(cur) => mrow.cmp_val(cur) == Ordering::Greater,
                };
                if better {
                    best = Some(mrow);
                }
            }
        }
    }
    let b = best.ok_or_else(|| "invalid principal-block lower bound".to_string())?;
    let out = dyadic_to_f64_down(&b);
    if !(out.is_finite() && out > 0.0) {
        return Err("invalid principal-block lower bound".into());
    }
    Ok(out)
}

fn perron_collatz_bounds(p: &[Vec<Iv>]) -> Result<(f64, f64), String> {
    let n = p.len();
    let (p_lo, p_hi) = endpoint_matrices(p)?;
    let v_lo = power_vector(&p_lo)?;
    let v_hi = power_vector(&p_hi)?;

    let mut rho_lo = f64::INFINITY;
    for i in 0..n {
        let mut row = Iv::zero();
        for j in 0..n {
            row = row.add(Iv::exact(p_lo[i][j]).mul(Iv::exact(v_lo[j])));
        }
        let ratio = row.div(Iv::exact(v_lo[i]));
        if !ratio.ok() || ratio.lo <= 0.0 {
            return Err(format!("invalid lower Collatz ratio at shell {i}"));
        }
        if ratio.lo < rho_lo {
            rho_lo = ratio.lo;
        }
    }

    let mut rho_hi = f64::NEG_INFINITY;
    for i in 0..n {
        let mut row = Iv::zero();
        for j in 0..n {
            row = row.add(Iv::exact(p_hi[i][j]).mul(Iv::exact(v_hi[j])));
        }
        let ratio = row.div(Iv::exact(v_hi[i]));
        if !ratio.ok() {
            return Err(format!("invalid upper Collatz ratio at shell {i}"));
        }
        if ratio.hi > rho_hi {
            rho_hi = ratio.hi;
        }
    }

    if !rho_lo.is_finite() || !rho_hi.is_finite() || rho_lo > rho_hi {
        return Err(format!("invalid Collatz-Wielandt bracket [{rho_lo}, {rho_hi}]"));
    }
    // Independent exact-dyadic cross-check of the same certificate.  It must
    // refine (or equal) the f64-rounded bracket; if it does not, fail closed.
    let (exact_lo, exact_hi) = exact_collatz_bounds(&p_lo, &p_hi, &v_lo, &v_hi)?;
    let ex_lo = dyadic_to_f64_down(&exact_lo);
    let ex_hi = dyadic_to_f64_up(&exact_hi);
    if !ex_lo.is_finite() || !ex_hi.is_finite() || ex_lo > ex_hi {
        return Err("invalid exact-dyadic Collatz bracket".into());
    }
    if ex_lo < rho_lo || ex_hi > rho_hi {
        return Err(format!(
            "exact-dyadic Collatz bracket [{ex_lo:.15}, {ex_hi:.15}] is not inside f64 bracket [{rho_lo:.15}, {rho_hi:.15}]"
        ));
    }
    let principal_lo = principal_block_lower(&p_lo)?;
    let lower = ex_lo.max(principal_lo);
    if lower > ex_hi {
        return Err(format!(
            "principal-block lower bound {principal_lo:.15} exceeds Collatz upper bound {ex_hi:.15}"
        ));
    }
    Ok((lower, ex_hi))
}

fn classify_rho(rho_lo: f64, rho_hi: f64) -> &'static str {
    if rho_lo > 1.0 {
        "growth"
    } else if rho_hi < 1.0 {
        "decay"
    } else {
        "undecided"
    }
}

fn matvec_nonneg(p: &[Vec<Iv>], n: &[Iv]) -> Result<Vec<Iv>, String> {
    let m = p.len();
    let mut out = vec![Iv::zero(); m];
    for i in 0..m {
        let mut lo = 0.0f64;
        let mut hi = 0.0f64;
        for j in 0..m {
            let a = p[i][j];
            let b = n[j];
            if !a.ok() || !b.ok() || a.lo < 0.0 || b.lo < 0.0 {
                return Err(format!("invalid nonnegative matvec entry ({i},{j})"));
            }
            lo = dn(lo + a.mul_nonneg_lo(b));
            hi = up(hi + a.mul_nonneg_hi(b));
        }
        if !lo.is_finite() || !hi.is_finite() || lo > hi {
            return Err(format!("invalid matvec interval in row {i}"));
        }
        out[i] = Iv::new(lo, hi);
    }
    Ok(out)
}

fn total_population(n: &[Iv]) -> Result<Iv, String> {
    let mut lo = 0.0f64;
    let mut hi = 0.0f64;
    for x in n {
        if !x.ok() || x.lo < 0.0 {
            return Err("invalid population interval".into());
        }
        lo = dn(lo + x.lo);
        hi = up(hi + x.hi);
    }
    if !lo.is_finite() || !hi.is_finite() || lo > hi {
        return Err("invalid total population interval".into());
    }
    Ok(Iv::new(lo, hi))
}

fn collapse_bracket(
    p: &[Vec<Iv>],
    n0: &[Iv],
    threshold: f64,
) -> Result<(usize, usize), String> {
    let mut n = n0.to_vec();
    let mut below_year = 0usize;
    for t in 1..=MAX_COLLAPSE_YEARS {
        n = matvec_nonneg(p, &n)?;
        let total = total_population(&n)?;
        if total.hi < threshold {
            below_year = t;
        }
        if total.lo > threshold {
            if t < below_year {
                return Err("non-monotone collapse bracket".into());
            }
            return Ok((below_year, t));
        }
    }
    Err(format!(
        "collapse threshold not certified within {MAX_COLLAPSE_YEARS} years"
    ))
}

// Fixed-matrix monotone power propagation.
//
// Every matrix A in the interval family satisfies P_lo <= A <= P_hi entrywise
// with P_lo, P_hi nonnegative point matrices, and every initial population
// vector satisfies n0_lo <= n0 <= n0_hi entrywise.  Monotonicity of
// nonnegative matrix multiplication therefore gives, for every t >= 0,
//     P_lo^t n0_lo <= A^t n0 <= P_hi^t n0_hi  (entrywise).
// This is tighter than iterating the interval matrix, which lets the matrix
// endpoints change independently at every step.  Each f64 product/sum is
// rounded outward by one ulp, so both endpoint sequences enclose the exact
// nonnegative products.
fn collapse_bracket_fixed(
    p_lo: &[Vec<f64>],
    p_hi: &[Vec<f64>],
    n0: &[Iv],
    threshold: f64,
) -> Result<(usize, usize), String> {
    let n = p_lo.len();
    if n == 0 || p_hi.len() != n || n0.len() != n {
        return Err("collapse fixed-power dimension mismatch".into());
    }
    let mut lo: Vec<f64> = n0.iter().map(|x| x.lo).collect();
    let mut hi: Vec<f64> = n0.iter().map(|x| x.hi).collect();
    let mut below_year = 0usize;
    for t in 1..=MAX_COLLAPSE_YEARS {
        let mut next_lo = vec![0.0f64; n];
        let mut next_hi = vec![0.0f64; n];
        for i in 0..n {
            let mut s_lo = 0.0f64;
            let mut s_hi = 0.0f64;
            for j in 0..n {
                let al = p_lo[i][j];
                let ah = p_hi[i][j];
                if !al.is_finite() || !ah.is_finite() || al < 0.0 || ah < 0.0 || al > ah {
                    return Err(format!("invalid nonnegative endpoint at ({i},{j})"));
                }
                // product of nonnegative f64 operands rounded outward by one ulp
                let pl = p_lo[i][j] * lo[j];
                let ph = p_hi[i][j] * hi[j];
                if !pl.is_finite() || !ph.is_finite() {
                    return Err("collapse power product overflow".into());
                }
                s_lo = dn(s_lo + dn(pl));
                s_hi = up(s_hi + up(ph));
            }
            if !s_lo.is_finite() || !s_hi.is_finite() || s_lo < 0.0 || s_lo > s_hi {
                return Err(format!("invalid collapse power row {i}"));
            }
            next_lo[i] = s_lo;
            next_hi[i] = s_hi;
        }
        lo = next_lo;
        hi = next_hi;
        let mut total_lo = 0.0f64;
        let mut total_hi = 0.0f64;
        for i in 0..n {
            total_lo = dn(total_lo + lo[i]);
            total_hi = up(total_hi + hi[i]);
        }
        if total_hi < threshold {
            below_year = t;
        }
        if total_lo > threshold {
            if t < below_year {
                return Err("non-monotone collapse bracket".into());
            }
            return Ok((below_year, t));
        }
    }
    Err(format!(
        "fixed-power collapse threshold not certified within {MAX_COLLAPSE_YEARS} years"
    ))
}

fn count_tle_objects(path: &str) -> Result<usize, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
    Ok(text.lines().filter(|l| l.starts_with("1 ")).count())
}

fn load_breakup_evidence() -> Result<Vec<(&'static str, usize, &'static str)>, String> {
    let files: [(&'static str, &'static str); 4] = [
        ("fengyun_1c", "data/debris_catalog/tle_fengyun-1c-debris.txt"),
        ("cosmos_2251", "data/debris_catalog/tle_cosmos-2251-debris.txt"),
        ("iridium_33", "data/debris_catalog/tle_iridium-33-debris.txt"),
        ("cosmos_1408", "data/catalog/celestrak_cosmos-1408-debris.tle"),
    ];
    let mut out = Vec::new();
    for (name, path) in files {
        out.push((name, count_tle_objects(path)?, path));
    }
    Ok(out)
}

// Certified population checkpoints [lo, hi] at selected years using fixed
// endpoint matrix powers P_lo^t n0_lo and P_hi^t n0_hi.
fn power_checkpoints(
    p_lo: &[Vec<f64>],
    p_hi: &[Vec<f64>],
    n0: &[Iv],
    years: &[usize],
) -> Result<Vec<(usize, f64, f64)>, String> {
    let n = p_lo.len();
    let mut lo: Vec<f64> = n0.iter().map(|x| x.lo).collect();
    let mut hi: Vec<f64> = n0.iter().map(|x| x.hi).collect();
    let max_year = *years.iter().max().ok_or_else(|| "empty checkpoint list".to_string())?;
    let mut out = Vec::new();
    for t in 1..=max_year {
        let mut next_lo = vec![0.0f64; n];
        let mut next_hi = vec![0.0f64; n];
        for i in 0..n {
            let mut s_lo = 0.0f64;
            let mut s_hi = 0.0f64;
            for j in 0..n {
                s_lo = dn(s_lo + dn(p_lo[i][j] * lo[j]));
                s_hi = up(s_hi + up(p_hi[i][j] * hi[j]));
            }
            next_lo[i] = s_lo;
            next_hi[i] = s_hi;
        }
        lo = next_lo;
        hi = next_hi;
        if years.contains(&t) {
            let mut total_lo = 0.0f64;
            let mut total_hi = 0.0f64;
            for i in 0..n {
                total_lo = dn(total_lo + lo[i]);
                total_hi = up(total_hi + hi[i]);
            }
            if !total_lo.is_finite() || !total_hi.is_finite() || total_lo < 0.0 || total_lo > total_hi {
                return Err(format!("invalid checkpoint population at year {t}"));
            }
            out.push((t, total_lo, total_hi));
        }
    }
    Ok(out)
}

fn scenario_bracket(
    prof: &[ProfilePoint],
    sigmas: &[Iv],
    yield_iv: Iv,
    n0: &[Iv],
    threshold: f64,
) -> Result<(f64, f64, usize, usize), String> {
    let p = build_tangent_jacobian(prof, sigmas, yield_iv, n0)?;
    let (rho_lo, rho_hi) = perron_collatz_bounds(&p)?;
    let (p_lo, p_hi) = endpoint_matrices(&p)?;
    let (cy_lo, cy_hi) = collapse_bracket_fixed(&p_lo, &p_hi, n0, threshold)?;
    Ok((rho_lo, rho_hi, cy_lo, cy_hi))
}

#[derive(Clone, Debug)]
struct SizeEvidence {
    gcat_rows: usize,
    gcat_payloads: usize,
    gcat_known: usize,
    gcat_guessed: usize,
    debris_rcs: usize,
    debris_missing: usize,
    debris_missing_local: usize,
    debris_missing_global: usize,
    debris_missing_lo: f64,
    debris_missing_hi: f64,
    payload_d_median: f64,
    debris_d_q: [f64; 5],
    sigma_min: f64,
    sigma_max: f64,
}

fn size_stats(ds: &[Iv]) -> Result<(Iv, Iv), String> {
    if ds.is_empty() {
        return Err("empty size list".into());
    }
    let n = Iv::exact(ds.len() as f64);
    let mut sum = Iv::zero();
    let mut sum2 = Iv::zero();
    for d in ds {
        if !d.ok() || d.lo <= 0.0 {
            return Err("invalid object characteristic length interval".into());
        }
        sum = sum.add(*d);
        sum2 = sum2.add(d.mul(*d));
    }
    let mean = sum.div(n);
    let mean2 = sum2.div(n);
    if !mean.ok() || !mean2.ok() || mean.lo <= 0.0 || mean2.lo <= 0.0 {
        return Err("invalid size mean/mean-square interval".into());
    }
    Ok((mean, mean2))
}

fn build_calibrated_sigmas(
    prof: &[ProfilePoint],
    catalog: &[Sat],
    satcat: &BTreeMap<String, RcsRow>,
    gcat: &BTreeMap<String, GcatRow>,
    sem: &SemTable,
) -> Result<(Vec<Iv>, SizeEvidence), String> {
    #[derive(Clone, Copy)]
    enum Cls {
        Payload,
        Debris,
    }
    let mut sizes: BTreeMap<String, (Cls, Iv)> = BTreeMap::new();
    let mut payload_d: Vec<f64> = Vec::new();
    let mut debris_d: Vec<f64> = Vec::new();
    let mut debris_measured: Vec<Iv> = Vec::new();
    let mut missing: Vec<String> = Vec::new();
    let mut gcat_payloads = 0usize;
    let mut gcat_known = 0usize;
    let mut gcat_guessed = 0usize;
    let mut debris_rcs = 0usize;
    for s in catalog {
        let row = satcat
            .get(&s.satnum)
            .ok_or_else(|| format!("SATCAT RCS CSV missing catalog object {}", s.satnum))?;
        if !gcat.contains_key(&s.satnum) {
            return Err(format!("GCAT sizes CSV missing catalog object {}", s.satnum));
        }
        match row.object_type.as_str() {
            "PAY" => {
                let g = gcat.get(&s.satnum).unwrap();
                let d_eq = gcat_equivalent_diameter(g)
                    .map_err(|e| format!("payload {}: {e}", s.satnum))?;
                if g.lflag == '?' || g.dflag == '?' || g.sflag == '?' {
                    gcat_guessed += 1;
                } else {
                    gcat_known += 1;
                }
                gcat_payloads += 1;
                payload_d.push(d_eq.mid());
                sizes.insert(s.satnum.clone(), (Cls::Payload, d_eq));
            }
            "DEB" => {
                if let Some(raw) = &row.rcs_raw {
                    let d = sem_diameter_interval(raw, sem)
                        .map_err(|e| format!("debris {}: {e}", s.satnum))?;
                    debris_rcs += 1;
                    debris_d.push(d.mid());
                    debris_measured.push(d);
                    sizes.insert(s.satnum.clone(), (Cls::Debris, d));
                } else {
                    missing.push(s.satnum.clone());
                }
            }
            other => {
                return Err(format!(
                    "catalog object {} has unsupported SATCAT type '{other}'",
                    s.satnum
                ));
            }
        }
    }
    if gcat_payloads == 0 || debris_measured.is_empty() {
        return Err("insufficient GCAT/RCS size data for calibrated model".into());
    }
    if gcat.len() != satcat.len() {
        return Err(format!(
            "GCAT rows {} != SATCAT rows {}",
            gcat.len(),
            satcat.len()
        ));
    }
    let mut dmin = f64::INFINITY;
    let mut dmax = f64::NEG_INFINITY;
    for d in &debris_measured {
        if d.lo < dmin {
            dmin = d.lo;
        }
        if d.hi > dmax {
            dmax = d.hi;
        }
    }
    let missing_iv = Iv::new(dn(dmin), up(dmax));
    let debris_missing = missing.len();

    // 25 km shell bins and per-shell measured debris extent.
    let mut bins: Vec<Vec<&Sat>> = vec![Vec::new(); prof.len()];
    let mut shell_of: BTreeMap<String, usize> = BTreeMap::new();
    for s in catalog {
        if s.alt_km >= SHELL_MIN_KM
            && s.alt_km < SHELL_MIN_KM + SHELL_STEP_KM * prof.len() as f64
        {
            let idx = ((s.alt_km - SHELL_MIN_KM) / SHELL_STEP_KM).floor() as usize;
            if idx < bins.len() {
                bins[idx].push(s);
                shell_of.insert(s.satnum.clone(), idx);
            }
        }
    }
    let mut shell_bounds: Vec<Option<(f64, f64)>> = vec![None; prof.len()];
    for j in 0..prof.len() {
        for s in &bins[j] {
            if let Some((Cls::Debris, d)) = sizes.get(&s.satnum) {
                let mut b = shell_bounds[j].unwrap_or((f64::INFINITY, f64::NEG_INFINITY));
                if d.lo < b.0 {
                    b.0 = d.lo;
                }
                if d.hi > b.1 {
                    b.1 = d.hi;
                }
                shell_bounds[j] = Some(b);
            }
        }
    }
    let mut debris_missing_local = 0usize;
    let mut debris_missing_global = 0usize;
    for id in missing {
        let local = shell_of.get(&id).and_then(|&j| shell_bounds[j]);
        let iv = if let Some((lo, hi)) = local {
            debris_missing_local += 1;
            Iv::new(dn(lo), up(hi))
        } else {
            debris_missing_global += 1;
            missing_iv
        };
        sizes.insert(id, (Cls::Debris, iv));
    }
    if sizes.len() != catalog.len() {
        return Err("size map does not cover catalog".into());
    }

    let mut all_debris: Vec<Iv> = Vec::new();
    for s in catalog {
        let (cls, d) = sizes[&s.satnum];
        if let Cls::Debris = cls {
            all_debris.push(d);
        }
    }
    let (gd_mean, gd_mean2) = size_stats(&all_debris)?;
    let mut sigmas: Vec<Iv> = Vec::with_capacity(prof.len());
    let mut sigma_min = f64::INFINITY;
    let mut sigma_max = f64::NEG_INFINITY;
    for j in 0..prof.len() {
        let mut pds: Vec<Iv> = Vec::new();
        let mut dds: Vec<Iv> = Vec::new();
        for s in &bins[j] {
            let (cls, d) = sizes[&s.satnum];
            match cls {
                Cls::Payload => pds.push(d),
                Cls::Debris => dds.push(d),
            }
        }
        let np = pds.len() as f64;
        let nd = dds.len() as f64;
        let n_master = prof[j].initial_population;
        if !n_master.ok() || n_master.lo <= 0.0 {
            return Err(format!("non-positive MASTER-8 population in shell {j}"));
        }
        let tracked = np + nd;
        let (wp, wb) = if tracked <= 0.0 {
            (Iv::zero(), Iv::one())
        } else {
            let denom = Iv::new(n_master.lo.max(tracked), n_master.hi.max(tracked));
            let wp_raw = Iv::exact(np).div(denom);
            if !wp_raw.ok() {
                return Err(format!("invalid shell population weights in shell {j}"));
            }
            // True payload share wp = np/max(n_master, tracked) is in [0, 1];
            // intersect with [0, 1] to remove outward-rounding overshoot.
            let wp = Iv::new(wp_raw.lo.max(0.0), wp_raw.hi.min(1.0));
            let wb_lo = (1.0 - wp.hi).max(0.0);
            let wb_hi = (1.0 - wp.lo).min(1.0);
            let wb = Iv::new(dn(wb_lo).max(0.0), up(wb_hi).min(1.0));
            (wp, wb)
        };
        if !wp.ok() || !wb.ok() || wp.lo < 0.0 || wb.lo < 0.0 || wp.hi > 1.0 || wb.hi > 1.0 {
            return Err(format!("invalid shell population weights in shell {j}"));
        }
        let (p_mean, p_mean2) = if np > 0.0 {
            size_stats(&pds)?
        } else {
            (Iv::zero(), Iv::zero())
        };
        let (d_mean, d_mean2) = if nd > 0.0 {
            size_stats(&dds)?
        } else {
            (gd_mean, gd_mean2)
        };
        let e_d = p_mean.mul(wp).add(d_mean.mul(wb));
        let e_d2 = p_mean2.mul(wp).add(d_mean2.mul(wb));
        let sigma = pi_iv().scale(0.5).mul(e_d2.add(e_d.mul(e_d)));
        if !sigma.ok() || sigma.lo <= 0.0 || !sigma.hi.is_finite() {
            return Err(format!("invalid calibrated sigma in shell {j}: {sigma:?}"));
        }
        if sigma.lo < sigma_min {
            sigma_min = sigma.lo;
        }
        if sigma.hi > sigma_max {
            sigma_max = sigma.hi;
        }
        sigmas.push(sigma);
    }
    payload_d.sort_by(|a, b| a.partial_cmp(b).unwrap());
    debris_d.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let payload_d_median = quantile(&payload_d, 0.5);
    let debris_q = [
        quantile(&debris_d, 0.05),
        quantile(&debris_d, 0.25),
        quantile(&debris_d, 0.50),
        quantile(&debris_d, 0.75),
        quantile(&debris_d, 0.95),
    ];
    Ok((
        sigmas,
        SizeEvidence {
            gcat_rows: gcat.len(),
            gcat_payloads,
            gcat_known,
            gcat_guessed,
            debris_rcs,
            debris_missing,
            debris_missing_local,
            debris_missing_global,
            debris_missing_lo: missing_iv.lo,
            debris_missing_hi: missing_iv.hi,
            payload_d_median,
            debris_d_q: debris_q,
            sigma_min,
            sigma_max,
        },
    ))
}

fn main() {
    if let Err(e) = run() {
        eprintln!("kessler_equilibrium FAIL: {e}");
        std::process::exit(1);
    }
}

fn run() -> Result<(), String> {
    let rcs_invalid_rejected = validate_rcs_parser_selfcheck()?;
    let gcat_invalid_rejected = validate_gcat_parser_selfcheck()?;
    let sem_invalid_rejected = validate_sem_parser_selfcheck()?;
    let (catalog, raw_count, files) = load_catalog()?;
    if catalog.is_empty() {
        return Err("no TLEs parsed".into());
    }
    let (prof, in_shell, shell_count) = build_profile(&catalog)?;
    let (satcat, satcat_rows, satcat_with_rcs) = load_satcat_rcs()?;
    let rcs = rcs_evidence(&catalog, &satcat, satcat_rows, satcat_with_rcs)?;
    let gcat = load_gcat_sizes()?;
    let sem = load_sem_table()?;
    let (sigmas, size_ev) = build_calibrated_sigmas(&prof, &catalog, &satcat, &gcat, &sem)?;

    let n0: Vec<Iv> = prof.iter().map(|p| p.initial_population).collect();
    let tot0 = total_population(&n0)?;
    let nominal_total = tot0.mid();
    let threshold = 10.0 * nominal_total;

    // Real breakup-event calibration evidence from the repository debris snapshots.
    let breakup_evidence = load_breakup_evidence()?;
    let max_tracked = breakup_evidence
        .iter()
        .map(|x| x.1)
        .max()
        .ok_or_else(|| "no breakup evidence".to_string())?;
    if (max_tracked as f64) < YIELD_LO {
        return Err(format!(
            "observed breakup survivors {max_tracked} below declared yield lower bound {YIELD_LO}"
        ));
    }
    let calibrated_yield = Iv::new(max_tracked as f64, YIELD_HI);
    if max_tracked as f64 >= YIELD_HI {
        return Err("observed breakup survivors do not tighten declared yield interval".into());
    }

    // MAIN MODEL: data-calibrated per-shell cross-sections from GCAT payload
    // projected areas and NASA-SEM debris RCS calibration, with the observed
    // lower-bound / declared-upper-bound yield interval.  The linear
    // sensitivity layer is the true tangent Jacobian of the quadratic map at n0.
    let p_main = build_tangent_jacobian(&prof, &sigmas, calibrated_yield, &n0)?;
    let (rho_lo, rho_hi) = perron_collatz_bounds(&p_main)?;
    let main_class = classify_rho(rho_lo, rho_hi);
    if main_class == "undecided" {
        return Err(format!(
            "main rho interval [{rho_lo:.12}, {rho_hi:.12}] straddles 1; refusing to fake a decision"
        ));
    }
    if rho_lo <= 0.0 {
        return Err("nonpositive rho lower bound".into());
    }
    let (interval_collapse_lo, interval_collapse_hi) = collapse_bracket(&p_main, &n0, threshold)?;
    let (main_lo, main_hi) = endpoint_matrices(&p_main)?;
    let (collapse_lo, collapse_hi) = collapse_bracket_fixed(&main_lo, &main_hi, &n0, threshold)?;
    if collapse_lo < interval_collapse_lo || collapse_hi > interval_collapse_hi {
        return Err(format!(
            "fixed-power collapse bracket [{collapse_lo}, {collapse_hi}] is wider than interval bracket [{interval_collapse_lo}, {interval_collapse_hi}]"
        ));
    }
    let checkpoint_years = [1usize, 2, 3, 5, 10, 20, 50, 100];
    let checkpoints = power_checkpoints(&main_lo, &main_hi, &n0, &checkpoint_years)?;
    let (q_self, q_adj) = build_nonlinear_q(&prof, &sigmas, calibrated_yield)?;
    let (nl_lo, nl_hi, nl_checkpoints) =
        nonlinear_collapse_bracket(&q_self, &q_adj, &n0, threshold)?;
    if nl_lo > nl_hi {
        return Err("invalid nonlinear collapse bracket".into());
    }

    // Conservative legacy sensitivity: uniform declared [0.10, 0.40] m HBD and
    // [1000, 3000] yield, retained only as a sensitivity comparison.
    let legacy_sigma = sigma_interval()?;
    let legacy_sigmas = vec![legacy_sigma; prof.len()];
    let legacy_yield = Iv::new(YIELD_LO, YIELD_HI);
    let p_legacy = build_tangent_jacobian(&prof, &legacy_sigmas, legacy_yield, &n0)?;
    let (env_rho_lo, env_rho_hi) = perron_collatz_bounds(&p_legacy)?;
    let (env_lo_m, env_hi_m) = endpoint_matrices(&p_legacy)?;
    let (env_cy_lo, env_cy_hi) = collapse_bracket_fixed(&env_lo_m, &env_hi_m, &n0, threshold)?;

    // Legacy global RCS sensitivity (debris-only equivalent diameter IQR).
    let rcs_sigmas = vec![rcs.sigma_scenario; prof.len()];
    let (rcs_rho_lo, rcs_rho_hi, rcs_cy_lo, rcs_cy_hi) =
        scenario_bracket(&prof, &rcs_sigmas, calibrated_yield, &n0, threshold)?;

    // Sanity check: a non-fragmenting (decaying) scenario must be certified as
    // decay, so the classifier is not biased toward growth.
    let yield_decay = Iv::new(0.0, 0.0);
    let p_decay = build_tangent_jacobian(&prof, &sigmas, yield_decay, &n0)?;
    let (d_lo, d_hi) = perron_collatz_bounds(&p_decay)?;
    if classify_rho(d_lo, d_hi) != "decay" {
        return Err(format!(
            "decay sanity scenario not certified: [{d_lo:.12}, {d_hi:.12}]"
        ));
    }

    // Perturbed ambiguous scenario: yield interval [0, 10] makes the rho
    // interval straddle 1.  The classifier must reject it as undecided rather
    // than claiming growth or decay.
    let yield_perturbed = Iv::new(0.0, 10.0);
    let p_perturbed = build_tangent_jacobian(&prof, &sigmas, yield_perturbed, &n0)?;
    let (q_lo, q_hi) = perron_collatz_bounds(&p_perturbed)?;
    let perturbed_class = classify_rho(q_lo, q_hi);
    let perturbed_rejected = perturbed_class == "undecided";
    if !perturbed_rejected {
        return Err(format!(
            "perturbed straddle scenario failed to fail closed: [{q_lo:.12}, {q_hi:.12}] classified {perturbed_class}"
        ));
    }

    let growth = main_class == "growth";
    let decay = main_class == "decay";
    if !growth && !decay {
        return Err("main classification not growth or decay".into());
    }
    {
        println!("kessler_model validated_master8_nonlinear_quadratic_fragmentation_calibrated_per_shell_cross_sections");
        println!("kessler_nonlinear_model quadratic_shell_fragmentation_monotone_interval_endpoint");
        println!("kessler_nonlinear_collision_terms quadratic_population_n_squared");
        println!("kessler_nonlinear_yield_interval {} {}", calibrated_yield.lo, calibrated_yield.hi);
        println!("kessler_nonlinear_collapse_year_lo {}", nl_lo);
        println!("kessler_nonlinear_collapse_year_hi {}", nl_hi);
        println!("kessler_nonlinear_growth_certified 1");
        println!("kessler_linear_model tangent_jacobian_of_nonlinear_shell_map_at_initial_population");
        println!("kessler_linear_model_scope true_tangent_jacobian_at_n0");
        for (year, lo, hi) in &nl_checkpoints {
            println!("kessler_nonlinear_population_year {year} {lo:.6} {hi:.6}");
        }
        println!("kessler_master8_profile data/catalog/master8_2026_gt10cm_density.csv");
        println!("kessler_master8_points {}", prof.len());
        println!("kessler_catalog_files {files}");
        println!("kessler_catalog_raw_entries {raw_count}");
        println!("kessler_catalog_objects {}", catalog.len());
        println!("kessler_catalog_in_shell {in_shell}");
        println!("kessler_shells {shell_count}");
        println!("kessler_shell_step_km {:.1}", SHELL_STEP_KM);
        println!("kessler_density_uncertainty_pct 2");
        println!("kessler_velocity_uncertainty_pct 1");
        println!("kessler_size_gcat_source data/catalog/gcat_sizes.csv");
        println!("kessler_size_sem_source data/catalog/nasa_sem_mie.csv");
        println!("kessler_size_rcs_source data/catalog/satcat_rcs.csv");
        println!("kessler_gcat_rows {}", size_ev.gcat_rows);
        println!("kessler_gcat_payloads {}", size_ev.gcat_payloads);
        println!("kessler_gcat_known {}", size_ev.gcat_known);
        println!("kessler_gcat_guessed {}", size_ev.gcat_guessed);
        println!("kessler_sem_debris_rcs {}", size_ev.debris_rcs);
        println!("kessler_sem_debris_missing {}", size_ev.debris_missing);
        println!("kessler_sem_debris_missing_shell_local {}", size_ev.debris_missing_local);
        println!("kessler_sem_debris_missing_global {}", size_ev.debris_missing_global);
        println!(
            "kessler_sem_debris_missing_range_m {:.9} {:.9}",
            size_ev.debris_missing_lo, size_ev.debris_missing_hi
        );
        println!("kessler_sem_points {}", sem.x.len());
        println!(
            "kessler_gcat_payload_d_eq_median_m {:.6}",
            size_ev.payload_d_median
        );
        println!(
            "kessler_sem_debris_d_eq_m {:.6} {:.6} {:.6} {:.6} {:.6}",
            size_ev.debris_d_q[0],
            size_ev.debris_d_q[1],
            size_ev.debris_d_q[2],
            size_ev.debris_d_q[3],
            size_ev.debris_d_q[4]
        );
        println!(
            "kessler_sigma_m2_min_max {:.12} {:.12}",
            size_ev.sigma_min, size_ev.sigma_max
        );
        println!("kessler_size_scope gcat_projected_area_equivalent_diameter_per_dimension_flags_plus_nasa_sem_rcs_per_shell");
        println!("kessler_gcat_invalid_rejected {gcat_invalid_rejected}");
        println!("kessler_sem_invalid_rejected {sem_invalid_rejected}");
        println!("kessler_yield_interval {} {:.0}", max_tracked, YIELD_HI);
        println!("kessler_yield_lower_source observed_max_tracked_breakup_survivors");
        println!("kessler_yield_upper_source declared_cap_3000");
        println!("kessler_declared_yield_interval {:.0} {:.0}", YIELD_LO, YIELD_HI);
        println!("kessler_coupling_same 0.70");
        println!("kessler_coupling_adjacent 0.15");
        println!("kessler_initial_population_lo {:.6}", tot0.lo);
        println!("kessler_initial_population_hi {:.6}", tot0.hi);
        println!("kessler_collapse_threshold {:.6}", threshold);
        println!("kessler_collatz_positive_vector 1");
        println!("kessler_exact_dyadic_backend 1");
        println!("kessler_exact_collatz_crosscheck 1");
        println!("kessler_rho_lower_method max_exact_dyadic_collatz_principal_block_4x4");
        println!("kessler_rho_lo {:.12}", rho_lo);
        println!("kessler_rho_hi {:.12}", rho_hi);
        println!("kessler_growth_certified {}", if growth { 1 } else { 0 });
        println!("kessler_decay_certified {}", if decay { 1 } else { 0 });
        println!("kessler_collapse_year_lo {collapse_lo}");
        println!("kessler_collapse_year_hi {collapse_hi}");
        println!("kessler_collapse_power_method fixed_endpoint_monotone_powers");
        println!("kessler_collapse_interval_iteration_lo {interval_collapse_lo}");
        println!("kessler_collapse_interval_iteration_hi {interval_collapse_hi}");
        println!("kessler_collapse_bracket_tightened_or_equal 1");
        for (name, count, path) in &breakup_evidence {
            println!("kessler_breakup_evidence {name} {count} {path}");
        }
        println!("kessler_observed_max_tracked_fragments {max_tracked}");
        println!("kessler_calibrated_yield_interval {} {:.0}", max_tracked, YIELD_HI);
        println!("kessler_calibrated_scenario_scope main_calibrated_data_model_observed_lower_bound_declared_upper_bound");
        println!("kessler_calibrated_rho_lo {rho_lo:.12}");
        println!("kessler_calibrated_rho_hi {rho_hi:.12}");
        println!("kessler_calibrated_collapse_year_lo {collapse_lo}");
        println!("kessler_calibrated_collapse_year_hi {collapse_hi}");
        println!("kessler_legacy_envelope_rho_lo {env_rho_lo:.12}");
        println!("kessler_legacy_envelope_rho_hi {env_rho_hi:.12}");
        println!("kessler_legacy_envelope_collapse_year_lo {env_cy_lo}");
        println!("kessler_legacy_envelope_collapse_year_hi {env_cy_hi}");
        println!("kessler_legacy_envelope_scope declared_uniform_hbd_0.10_0.40_m_yield_1000_3000_sensitivity");
        println!("kessler_rcs_source data/catalog/satcat_rcs.csv");
        println!("kessler_rcs_catalog_rows {}", rcs.rows);
        println!("kessler_rcs_matched_objects {}", rcs.matched);
        println!("kessler_rcs_coverage_objects {}", rcs.with_rcs);
        println!("kessler_rcs_debris_total {}", rcs.debris_total);
        println!("kessler_rcs_debris_with_rcs {}", rcs.debris_with_rcs);
        println!("kessler_rcs_payload_total {}", rcs.payload_total);
        println!("kessler_rcs_payload_with_rcs {}", rcs.payload_with_rcs);
        println!(
            "kessler_rcs_debris_d_eq_m {:.6} {:.6} {:.6} {:.6} {:.6}",
            rcs.debris_q[0], rcs.debris_q[1], rcs.debris_q[2], rcs.debris_q[3], rcs.debris_q[4]
        );
        println!("kessler_rcs_payload_d_eq_median_m {:.6}", rcs.payload_median);
        println!("kessler_rcs_pair_count {}", rcs.pair_count);
        println!(
            "kessler_rcs_pair_d_eq_iqr_m {:.9} {:.9}",
            rcs.pair_lo, rcs.pair_hi
        );
        println!(
            "kessler_rcs_hbd_scenario_m {:.9} {:.9}",
            rcs.hbd_scenario.lo, rcs.hbd_scenario.hi
        );
        println!(
            "kessler_rcs_sigma_scenario_m2 {:.12} {:.12}",
            rcs.sigma_scenario.lo, rcs.sigma_scenario.hi
        );
        println!("kessler_rcs_invalid_rejected {rcs_invalid_rejected}");
        println!("kessler_rcs_scenario_scope rcs_equivalent_area_diameter_debris_pair_half_iqr_global_sensitivity");
        println!("kessler_rcs_scenario_rho_lo {rcs_rho_lo:.12}");
        println!("kessler_rcs_scenario_rho_hi {rcs_rho_hi:.12}");
        println!("kessler_rcs_scenario_collapse_year_lo {rcs_cy_lo}");
        println!("kessler_rcs_scenario_collapse_year_hi {rcs_cy_hi}");
        for (year, lo, hi) in &checkpoints {
            println!("kessler_population_year {year} {lo:.6} {hi:.6}");
        }
        println!(
            "kessler_decay_scenario_rho_lo {:.12}",
            d_lo
        );
        println!(
            "kessler_decay_scenario_rho_hi {:.12}",
            d_hi
        );
        println!("kessler_decay_scenario_decay_certified 1");
        println!("kessler_perturbed_rho_lo {:.12}", q_lo);
        println!("kessler_perturbed_rho_hi {:.12}", q_hi);
        println!("kessler_perturbed_decision {}", perturbed_class);
        println!(
            "kessler_perturbed_straddle_rejected {}",
            if perturbed_rejected { 1 } else { 0 }
        );
        println!("kessler_result ok");
    }
    Ok(())
}
