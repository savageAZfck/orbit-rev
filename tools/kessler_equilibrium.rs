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
// reported and used for a calibrated scenario bracket alongside the
// conservative declared [1000, 3000] yield envelope.
//
// Real object-size evidence: data/catalog/satcat_rcs.csv is a pinned filter of
// the public CelesTrak SATCAT (fetched 2026-12-27) restricted to the 14,577
// catalog NORAD IDs.  It carries the published median radar cross-section
// (RCS, m^2) where available.  RCS is not a physical diameter and is
// orientation- and shape-dependent; the tool therefore reports coverage and
// quantiles of the RCS-equivalent area diameter d_eq = 2*sqrt(RCS/pi), and
// uses the interquartile range of pairwise sums of measured DEBRIS d_eq values
// as an evidence-backed HBD scenario (not a confidence bound and not physical
// size).  The declared [0.10, 0.40] m HBD envelope remains the conservative
// main model because payload RCS coverage is sparse (360/11,896) and RCS is
// not direct size.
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
    density_km3: Iv,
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
    // Scenario bracket: outward-padded deterministic empirical IQR.
    let hbd_scenario = Iv::new(dn(pair_q25 * (1.0 - 1e-9)), up(pair_q75 * (1.0 + 1e-9)));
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
            density_km3: *dens,
            vrel_km_s: vrel,
            initial_population: n0,
        });
    }
    Ok((out, in_shell, bins.len()))
}

fn build_transport(
    prof: &[ProfilePoint],
    sigma: Iv,
    yield_iv: Iv,
) -> Result<Vec<Vec<Iv>>, String> {
    let n = prof.len();
    let year = Iv::exact(SEC_PER_YEAR);
    let km3_to_m3 = Iv::from_decimal("1e-9")?;
    let m_per_km = Iv::exact(1000.0);
    let one = Iv::one();
    let half = Iv::exact(0.5);
    let w_same = Iv::from_decimal("0.70")?;
    let w_adj = Iv::from_decimal("0.15")?;
    let w_edge = Iv::from_decimal("0.85")?;
    let mut p = vec![vec![Iv::zero(); n]; n];

    for j in 0..n {
        let r = prof[j]
            .density_km3
            .mul(km3_to_m3)
            .mul(sigma)
            .mul(prof[j].vrel_km_s.mul(m_per_km))
            .mul(year);
        if !r.ok() || r.lo < 0.0 || r.hi >= 0.5 {
            return Err(format!("invalid collision rate interval in shell {j}: {r:?}"));
        }
        // Loss: for every collision two objects are removed, i.e. one loss per
        // object in the shell per collision event; per-object rate r_j.
        p[j][j] = one.sub(r);
        let frag = yield_iv.mul(half).mul(r);
        if !frag.ok() || frag.lo < 0.0 {
            return Err(format!(
                "invalid fragment source interval in shell {j}: r={r:?} yield={yield_iv:?} half={half:?} frag={frag:?}"
            ));
        }
        if j == 0 {
            p[j][j] = p[j][j].add(frag.mul(w_edge));
            p[1][j] = p[1][j].add(frag.mul(w_adj));
        } else if j == n - 1 {
            p[j][j] = p[j][j].add(frag.mul(w_edge));
            p[n - 2][j] = p[n - 2][j].add(frag.mul(w_adj));
        } else {
            p[j][j] = p[j][j].add(frag.mul(w_same));
            p[j - 1][j] = p[j - 1][j].add(frag.mul(w_adj));
            p[j + 1][j] = p[j + 1][j].add(frag.mul(w_adj));
        }
    }
    for i in 0..n {
        for j in 0..n {
            let e = p[i][j];
            if !e.ok() || e.lo < 0.0 {
                return Err(format!("invalid/nonnegative transport entry ({i},{j}): {e:?}"));
            }
        }
    }
    Ok(p)
}

// Positive Perron vector approximation for a nonnegative point matrix via
// power iteration (used only to choose the positive Collatz-Wielandt test
// vector; the final bounds are evaluated with outward-rounded intervals).
fn power_vector(mat: &[Vec<f64>]) -> Result<Vec<f64>, String> {
    let n = mat.len();
    // Binary matrix powering: after 24 squarings we apply P^(2^24), which
    // converges to the Perron right eigenvector even for strongly varying
    // shell diagonal entries.  Every intermediate matrix is nonnegative and
    // normalized by its largest entry to avoid overflow.  The vector is only
    // a test vector for Collatz-Wielandt; all final ratio bounds are evaluated
    // with outward-rounded interval arithmetic.
    let mut b = mat.to_vec();
    for _ in 0..24 {
        let mut c = vec![vec![0.0f64; n]; n];
        for i in 0..n {
            for k in 0..n {
                let aik = b[i][k];
                if aik == 0.0 {
                    continue;
                }
                for j in 0..n {
                    let bkj = b[k][j];
                    if bkj != 0.0 {
                        c[i][j] += aik * bkj;
                    }
                }
            }
        }
        let mut mx = 0.0f64;
        for i in 0..n {
            for j in 0..n {
                if c[i][j] < 0.0 || !c[i][j].is_finite() {
                    return Err("power matrix became invalid".into());
                }
                if c[i][j] > mx {
                    mx = c[i][j];
                }
            }
        }
        if !mx.is_finite() || mx <= 0.0 {
            return Err("power matrix vanished".into());
        }
        for i in 0..n {
            for j in 0..n {
                c[i][j] /= mx;
            }
        }
        b = c;
    }
    let mut v = vec![0.0f64; n];
    for i in 0..n {
        let mut s = 0.0f64;
        for j in 0..n {
            s += b[i][j];
        }
        v[i] = s;
    }
    let total: f64 = v.iter().sum();
    if !total.is_finite() || total <= 0.0 {
        return Err("power vector failed: nonpositive total".into());
    }
    for x in v.iter_mut() {
        *x /= total;
    }
    if v.iter().any(|x| !x.is_finite()) {
        return Err("power vector failed: non-finite component".into());
    }
    // Extremely small components can underflow after powering; keep the test
    // vector strictly positive with a tiny sentinel.  Collatz-Wielandt still
    // applies to any strictly positive vector.
    for x in v.iter_mut() {
        if *x <= 0.0 {
            *x = 1e-300;
        }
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
    Ok((ex_lo, ex_hi))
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
    sigma: Iv,
    yield_iv: Iv,
    n0: &[Iv],
    threshold: f64,
) -> Result<(f64, f64, usize, usize), String> {
    let p = build_transport(prof, sigma, yield_iv)?;
    let (rho_lo, rho_hi) = perron_collatz_bounds(&p)?;
    let (p_lo, p_hi) = endpoint_matrices(&p)?;
    let (cy_lo, cy_hi) = collapse_bracket_fixed(&p_lo, &p_hi, n0, threshold)?;
    Ok((rho_lo, rho_hi, cy_lo, cy_hi))
}

fn main() {
    if let Err(e) = run() {
        eprintln!("kessler_equilibrium FAIL: {e}");
        std::process::exit(1);
    }
}

fn run() -> Result<(), String> {
    let rcs_invalid_rejected = validate_rcs_parser_selfcheck()?;
    let (catalog, raw_count, files) = load_catalog()?;
    if catalog.is_empty() {
        return Err("no TLEs parsed".into());
    }
    let (prof, in_shell, shell_count) = build_profile(&catalog)?;
    let sigma = sigma_interval()?;
    let yield_main = Iv::new(YIELD_LO, YIELD_HI);
    let p_main = build_transport(&prof, sigma, yield_main)?;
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

    let n0: Vec<Iv> = prof.iter().map(|p| p.initial_population).collect();
    let tot0 = total_population(&n0)?;
    let nominal_total = tot0.mid();
    let threshold = 10.0 * nominal_total;
    let (interval_collapse_lo, interval_collapse_hi) = collapse_bracket(&p_main, &n0, threshold)?;
    let (main_lo, main_hi) = endpoint_matrices(&p_main)?;
    let (collapse_lo, collapse_hi) = collapse_bracket_fixed(&main_lo, &main_hi, &n0, threshold)?;
    // The fixed-endpoint power bound must enclose the (weaker) interval-matrix
    // iteration bracket: it can only tighten, never contradict.
    if collapse_lo < interval_collapse_lo || collapse_hi > interval_collapse_hi {
        return Err(format!(
            "fixed-power collapse bracket [{collapse_lo}, {collapse_hi}] is wider than interval bracket [{interval_collapse_lo}, {interval_collapse_hi}]"
        ));
    }

    // Multi-year certified population checkpoints under the full interval family.
    let checkpoint_years = [1usize, 10, 50, 100, 200, 500, 1000, 2000];
    let checkpoints = power_checkpoints(&main_lo, &main_hi, &n0, &checkpoint_years)?;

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
    let (cal_rho_lo, cal_rho_hi, cal_cy_lo, cal_cy_hi) =
        scenario_bracket(&prof, sigma, calibrated_yield, &n0, threshold)?;
    if classify_rho(cal_rho_lo, cal_rho_hi) != "growth" {
        return Err(format!(
            "calibrated scenario not growth certified: [{cal_rho_lo:.12}, {cal_rho_hi:.12}]"
        ));
    }
    if cal_rho_lo < rho_lo || cal_rho_hi > rho_hi {
        return Err("calibrated scenario rho bracket not tighter than declared envelope".into());
    }
    if cal_cy_lo < collapse_lo || cal_cy_hi > collapse_hi {
        return Err("calibrated scenario collapse bracket not tighter than declared envelope".into());
    }

    // Real object-size evidence from the pinned CelesTrak SATCAT RCS extract.
    let (satcat, satcat_rows, satcat_with_rcs) = load_satcat_rcs()?;
    let rcs = rcs_evidence(&catalog, &satcat, satcat_rows, satcat_with_rcs)?;
    let (rcs_rho_lo, rcs_rho_hi, rcs_cy_lo, rcs_cy_hi) =
        scenario_bracket(&prof, rcs.sigma_scenario, calibrated_yield, &n0, threshold)?;
    if classify_rho(rcs_rho_lo, rcs_rho_hi) != "growth" {
        return Err(format!(
            "RCS size scenario not growth certified: [{rcs_rho_lo:.12}, {rcs_rho_hi:.12}]"
        ));
    }
    if rcs_rho_lo < rho_lo || rcs_rho_hi > rho_hi {
        return Err("RCS size scenario rho bracket not tighter than declared envelope".into());
    }
    if rcs_cy_lo < collapse_lo || rcs_cy_hi > collapse_hi {
        return Err("RCS size scenario collapse bracket not tighter than declared envelope".into());
    }

    // Sanity check: a non-fragmenting (decaying) scenario must be certified as
    // decay, so the classifier is not biased toward growth.
    let yield_decay = Iv::new(0.0, 0.0);
    let p_decay = build_transport(&prof, sigma, yield_decay)?;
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
    let p_perturbed = build_transport(&prof, sigma, yield_perturbed)?;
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
    if growth {
        println!("kessler_model validated_master8_interval_transport");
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
        println!("kessler_sigma_interval_m2 {:.12} {:.12}", sigma.lo, sigma.hi);
        println!("kessler_yield_interval {:.0} {:.0}", YIELD_LO, YIELD_HI);
        println!("kessler_coupling_same 0.70");
        println!("kessler_coupling_adjacent 0.15");
        println!("kessler_initial_population_lo {:.6}", tot0.lo);
        println!("kessler_initial_population_hi {:.6}", tot0.hi);
        println!("kessler_collapse_threshold {:.6}", threshold);
        println!("kessler_collatz_positive_vector 1");
        println!("kessler_exact_dyadic_backend 1");
        println!("kessler_exact_collatz_crosscheck 1");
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
        println!("kessler_calibrated_scenario_scope observed_surviving_tracked_fragments_lower_bound");
        println!("kessler_calibrated_rho_lo {cal_rho_lo:.12}");
        println!("kessler_calibrated_rho_hi {cal_rho_hi:.12}");
        println!("kessler_calibrated_collapse_year_lo {cal_cy_lo}");
        println!("kessler_calibrated_collapse_year_hi {cal_cy_hi}");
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
        println!("kessler_rcs_scenario_scope rcs_equivalent_area_diameter_debris_pair_iqr_not_physical_size_not_confidence_interval");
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
    } else {
        // The main real-data model is expected to show growth under the
        // declared interval calibration; if it does not, print an explicit
        // undecided/decay result instead of forcing a growth claim.
        println!("kessler_model validated_master8_interval_transport");
        println!("kessler_shells {shell_count}");
        println!("kessler_rho_lo {:.12}", rho_lo);
        println!("kessler_rho_hi {:.12}", rho_hi);
        println!("kessler_growth_certified 0");
        println!("kessler_decay_certified {}", if decay { 1 } else { 0 });
        if decay {
            println!("kessler_result ok");
        } else {
            return Err("main classification not growth or decay".into());
        }
    }
    Ok(())
}
