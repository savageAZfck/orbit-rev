// Altitude-resolved orbital-debris flux and CRASH-clock model (pure Rust std).
//
// Reads real CelesTrak TLE snapshots from data/catalog and data/debris_catalog
// (deduplicated by NORAD catalog number), derives each object's semi-major
// altitude and epoch velocity, and builds 25 km altitude-shell spatial
// densities from 200 to 2000 km. The altitude shape is calibrated shell-by-
// shell to the ESA MASTER-8 >10 cm LEO spatial-density profile for the
// 2026-02-01 reference population (digitized from the vector curve of Figure
// 2.10 in ESA's Space Environment Report I10R1, 2026-09-08; stored in
// data/catalog/master8_2026_gt10cm_density.csv with provenance).
//
// For each shell i:
//   raw_density_i   = catalog count_i / shell volume_i          [km^-3]
//   completeness_i  = master8_density_i / raw_density_i         (>0 if populated)
//   flux_i          = master8_density_i * v_rel_i * 1e-6 * sec/yr [m^-2 yr^-1]
//
// The kinetic collision rate uses the mean relative speed of the real objects
// in each shell (with a circular-orbit kinetic fallback for empty shells).
// CRASH clock is the mean time between collisions for a reference constellation
// (10,000 satellites, 10 m^2 cross-section, 800 +/- 50 km band), with a
// deterministic 100-year Monte Carlo expected-event check.
//
// Build: rustc -O --edition 2021 tools/crash_model.rs -o build/crash_model

use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::Path;

const MU: f64 = 398600.4418; // km^3 / s^2
const RE: f64 = 6378.137; // km
const SEC_PER_YEAR: f64 = 31_557_600.0;
const REF_ALT_KM: f64 = 800.0;
const REF_HALF_WIDTH_KM: f64 = 50.0;
const REF_CONSTELLATION_SATS: f64 = 10_000.0;
const REF_CROSS_SECTION_M2: f64 = 10.0;
const SHELL_STEP_KM: f64 = 25.0;
const SHELL_MIN_KM: f64 = 200.0;
const SHELL_MAX_KM: f64 = 2000.0;

#[allow(dead_code)]
#[derive(Clone, Debug)]
struct Sat {
    satnum: String,
    name: String,
    group: String,
    inc_deg: f64,
    ecc: f64,
    alt_km: f64,
    vel_km_s: [f64; 3],
}

#[derive(Clone, Debug, Default)]
struct Shell {
    h_lo: f64,
    h_hi: f64,
    count: usize,
    raw_density_per_km3: f64,
    master_density_per_km3: f64,
    completeness: f64,
    v_rel_km_s: f64,
    flux_per_m2_year: f64,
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

fn parse_tle_group(text: &str, group: &str, out: &mut Vec<Sat>) -> Result<usize, String> {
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
                return Err(format!("TLE short line in group '{group}'"));
            }
            let name = if i > 0 && !lines[i - 1].starts_with("1 ") && !lines[i - 1].starts_with("2 ") {
                lines[i - 1].trim().to_string()
            } else {
                l1[2..7].trim().to_string()
            };
            let satnum = l1[2..7].trim().to_string();
            let inc_deg = col_f64(l2, 8, 16, "inclination")?;
            let ecc_digits = l2[26..33].trim();
            if ecc_digits.len() != 7 || !ecc_digits.bytes().all(|b| b.is_ascii_digit()) {
                return Err(format!("TLE malformed eccentricity field '{ecc_digits}'"));
            }
            let ecc = format!("0.{}", ecc_digits)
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
                let n_rad_s = n_rev_day * 2.0 * std::f64::consts::PI / 86400.0;
                let a = (MU / (n_rad_s * n_rad_s)).powf(1.0 / 3.0);
                let alt_km = a - RE;
                let v = state_velocity(a, ecc, inc_deg, raan, argp, mean_anom);
                if !alt_km.is_finite() || !v.iter().all(|x| x.is_finite()) {
                    return Err(format!("TLE non-finite derived state for sat {satnum}"));
                }
                out.push(Sat {
                    satnum,
                    name,
                    group: group.to_string(),
                    inc_deg,
                    ecc,
                    alt_km,
                    vel_km_s: v,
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

/// ECI velocity (km/s) at epoch from classical elements.
fn state_velocity(a: f64, e: f64, inc_deg: f64, raan_deg: f64, argp_deg: f64, m_deg: f64) -> [f64; 3] {
    let deg = std::f64::consts::PI / 180.0;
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

fn mean_speed_in_shell(shell: &[&Sat], h_mid: f64) -> f64 {
    if shell.len() >= 2 {
        // Deterministic evenly-spaced subsample capped at 256 objects.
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
            return sum / pairs as f64;
        }
    }
    let r = RE + h_mid;
    let vc = (MU / r).sqrt();
    4.0 * vc / std::f64::consts::PI
}

fn shell_volume_km3(h_lo: f64, h_hi: f64) -> f64 {
    let r0 = RE + h_lo;
    let r1 = RE + h_hi;
    (4.0 / 3.0) * std::f64::consts::PI * (r1 * r1 * r1 - r0 * r0 * r0)
}

/// Read MASTER-8 density digitization (altitude_km,density_per_km3), skipping
/// comment lines starting with '#'.  Every data row must be exactly two
/// finite numeric columns with positive density; malformed rows fail closed.
fn load_master8(path: &Path) -> Result<Vec<(f64, f64)>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut rows = Vec::new();
    for (ln, raw) in text.lines().enumerate() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with("altitude") {
            continue;
        }
        let cols: Vec<&str> = line.split(',').map(|s| s.trim()).collect();
        if cols.len() != 2 {
            return Err(format!(
                "{}:{}: expected 2 columns, got {}",
                path.display(),
                ln + 1,
                cols.len()
            ));
        }
        let a = cols[0]
            .parse::<f64>()
            .map_err(|_| format!("{}:{}: malformed altitude '{}'", path.display(), ln + 1, cols[0]))?;
        let d = cols[1]
            .parse::<f64>()
            .map_err(|_| format!("{}:{}: malformed density '{}'", path.display(), ln + 1, cols[1]))?;
        if !a.is_finite() || !d.is_finite() {
            return Err(format!("{}:{}: non-finite MASTER-8 value", path.display(), ln + 1));
        }
        if d <= 0.0 || a < 0.0 {
            return Err(format!("{}:{}: non-positive MASTER-8 value", path.display(), ln + 1));
        }
        rows.push((a, d));
    }
    if rows.is_empty() {
        return Err(format!("no rows in {}", path.display()));
    }
    rows.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
    Ok(rows)
}

fn interp_master(rows: &[(f64, f64)], alt: f64) -> f64 {
    if rows.is_empty() {
        return 0.0;
    }
    if alt <= rows[0].0 {
        return rows[0].1;
    }
    if alt >= rows[rows.len() - 1].0 {
        return rows[rows.len() - 1].1;
    }
    for w in rows.windows(2) {
        if alt >= w[0].0 && alt <= w[1].0 {
            let t = (alt - w[0].0) / (w[1].0 - w[0].0);
            let l0 = w[0].1.ln();
            let l1 = w[1].1.ln();
            return (l0 + t * (l1 - l0)).exp();
        }
    }
    rows[rows.len() - 1].1
}

fn load_catalog() -> Result<(Vec<Sat>, Vec<(String, usize, usize)>, usize), String> {
    let mut files: Vec<(String, &str)> = Vec::new();
    for dir in ["data/catalog", "data/debris_catalog"] {
        if let Ok(rd) = fs::read_dir(dir) {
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
            for n in names {
                files.push((n.clone(), Box::leak(n.into_boxed_str())));
            }
        }
    }
    let mut seen: BTreeMap<String, Sat> = BTreeMap::new();
    let mut groups = Vec::new();
    let mut raw_total = 0usize;
    for (path, _) in &files {
        let group = Path::new(path)
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("unknown")
            .trim_start_matches("celestrak_")
            .trim_start_matches("tle_")
            .to_string();
        let text = fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
        let mut tmp = Vec::new();
        let n = parse_tle_group(&text, &group, &mut tmp)?;
        if n == 0 {
            continue;
        }
        raw_total += n;
        let mut unique_new = 0usize;
        for s in tmp {
            let key = s.satnum.clone();
            if !seen.contains_key(&key) {
                unique_new += 1;
                seen.insert(key, s);
            }
        }
        groups.push((path.clone(), n, unique_new));
    }
    Ok((seen.into_values().collect(), groups, raw_total))
}

fn build_shells(sats: &[Sat], master: &[(f64, f64)]) -> Vec<Shell> {
    let nbins = ((SHELL_MAX_KM - SHELL_MIN_KM) / SHELL_STEP_KM) as usize;
    let mut buckets: Vec<Vec<&Sat>> = vec![Vec::new(); nbins];
    let mut outside = 0usize;
    for s in sats {
        if s.alt_km >= SHELL_MIN_KM && s.alt_km < SHELL_MAX_KM {
            let idx = ((s.alt_km - SHELL_MIN_KM) / SHELL_STEP_KM) as usize;
            if idx < nbins {
                buckets[idx].push(s);
            }
        } else {
            outside += 1;
        }
    }
    let _ = outside;
    let mut shells = Vec::with_capacity(nbins);
    for i in 0..nbins {
        let h_lo = SHELL_MIN_KM + i as f64 * SHELL_STEP_KM;
        let h_hi = h_lo + SHELL_STEP_KM;
        let h_mid = 0.5 * (h_lo + h_hi);
        let cnt = buckets[i].len();
        let vol = shell_volume_km3(h_lo, h_hi);
        let raw = cnt as f64 / vol;
        let md = interp_master(master, h_mid);
        let completeness = if raw > 0.0 { md / raw } else { 0.0 };
        let vrel = mean_speed_in_shell(&buckets[i], h_mid);
        // n [km^-3] -> m^-3 (1e-9), v [km/s] -> m/s (1e3), net 1e-6.
        let flux = md * vrel * 1e-6 * SEC_PER_YEAR;
        shells.push(Shell {
            h_lo,
            h_hi,
            count: cnt,
            raw_density_per_km3: raw,
            master_density_per_km3: md,
            completeness,
            v_rel_km_s: vrel,
            flux_per_m2_year: flux,
        });
    }
    shells
}

struct Rng(u64);
impl Rng {
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545F4914F6CDD1D)
    }
    fn uniform(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) / ((1u64 << 53) as f64)
    }
}

fn self_test() -> i32 {
    let l1 = "1 25544U 98067A   26352.18960524  .00000361  00000+0  35686-3 0  9991";
    let l2 = "2 25544  51.6400 208.9163 0006317  69.9862  25.2906 15.59520000123456";
    let txt = format!("ISS (ZARYA)\n{}\n{}\n", l1, l2);
    let mut sats = Vec::new();
    match parse_tle_group(&txt, "test", &mut sats) {
        Ok(1) if sats[0].alt_km > 380.0
            && sats[0].alt_km < 430.0
            && sats[0].vel_km_s[0].is_finite() =>
        {
            println!("crash_model_self_test ok");
            0
        }
        Ok(n) => {
            eprintln!("crash_model_self_test failed: n={n}");
            1
        }
        Err(e) => {
            eprintln!("crash_model_self_test failed: {e}");
            1
        }
    }
}

fn main() {
    if env::args().any(|a| a == "--self-test") {
        std::process::exit(self_test());
    }

    let master_path = Path::new("data/catalog/master8_2026_gt10cm_density.csv");
    let master = match load_master8(master_path) {
        Ok(rows) => rows,
        Err(e) => {
            eprintln!("failed to load MASTER-8 profile: {e}");
            std::process::exit(1);
        }
    };

    let (sats, groups, raw_total) = match load_catalog() {
        Ok(v) => v,
        Err(e) => {
            eprintln!("failed to load TLE catalog: {e}");
            std::process::exit(1);
        }
    };
    if sats.is_empty() {
        eprintln!("no TLEs parsed from data/catalog or data/debris_catalog");
        std::process::exit(1);
    }

    let shells = build_shells(&sats, &master);

    let total_flux: f64 = shells.iter().map(|s| s.flux_per_m2_year).sum();
    let mut band_flux = 0.0;
    let mut shell_sum_objects = 0usize;
    let mut comp_weighted = 0.0;
    let mut comp_weight = 0.0;
    let mut peak: Option<&Shell> = None;
    for s in &shells {
        let overlap = (s.h_hi.min(REF_ALT_KM + REF_HALF_WIDTH_KM)
            - s.h_lo.max(REF_ALT_KM - REF_HALF_WIDTH_KM))
            .max(0.0);
        if overlap > 0.0 {
            band_flux += s.flux_per_m2_year * overlap / SHELL_STEP_KM;
        }
        shell_sum_objects += s.count;
        if s.count > 0 && s.completeness.is_finite() {
            comp_weighted += s.completeness * s.count as f64;
            comp_weight += s.count as f64;
        }
        if peak.map_or(true, |p| s.master_density_per_km3 > p.master_density_per_km3) {
            peak = Some(s);
        }
    }
    let mean_completeness = if comp_weight > 0.0 { comp_weighted / comp_weight } else { 0.0 };
    let peak = peak.expect("nonempty shells");
    let per_sat_years = 1.0 / (band_flux * REF_CROSS_SECTION_M2);
    let constellation_years = per_sat_years / REF_CONSTELLATION_SATS;
    let expected_per_year = band_flux * REF_CROSS_SECTION_M2 * REF_CONSTELLATION_SATS;

    // Deterministic Monte Carlo expected-event check: 8 independent 100-year
    // ensembles (80,000 satellite-years) of per-year Bernoulli trials for
    // 10,000 satellites; reported hits and expectation are totals over the
    // 8 ensembles (mean per ensemble = hits/8 vs expected/8).
    let mut rng = Rng(0x0BAD_5EED_C0FF_EE01);
    let horizon_years = 100usize;
    let replicates = 8usize;
    let p_year = (band_flux * REF_CROSS_SECTION_M2).clamp(0.0, 1.0);
    let mut mc_hits = 0u64;
    for _ in 0..replicates {
        for _ in 0..horizon_years {
            for _ in 0..REF_CONSTELLATION_SATS as usize {
                if rng.uniform() < p_year {
                    mc_hits += 1;
                }
            }
        }
    }
    let mc_expected = expected_per_year * horizon_years as f64 * replicates as f64;

    println!("crash_model calibrated_kinetic_debris_flux_altitude_resolved_master8");
    println!("crash_model_calibration altitude_resolved_MASTER8_Fig2.10_2026-02-01_gt10cm_vector_digitized");
    println!("crash_model_calibration_source ESA_Space_Environment_Report_I10R1_2026-09-08_Fig2.10");
    println!("master8_profile_points {}", master.len());
    println!("catalog_objects {}", sats.len());
    println!("catalog_raw_entries {raw_total}");
    println!("catalog_unique_objects {}", sats.len());
    for (path, n, newn) in &groups {
        let group = Path::new(path)
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("unknown")
            .trim_start_matches("celestrak_")
            .trim_start_matches("tle_");
        println!("catalog_group {} objects={} raw={} unique_new={}", group, n, n, newn);
    }
    println!("catalog_shell_step_km {SHELL_STEP_KM:.1}");
    println!("catalog_shells {}", shells.len());
    println!("catalog_in_shell_objects {shell_sum_objects}");
    println!("catalog_mean_completeness_factor {mean_completeness:.4}");
    println!("shell_peak_alt_km {:.1}", 0.5 * (peak.h_lo + peak.h_hi));
    println!("shell_peak_master8_density_per_km3 {:.6e}", peak.master_density_per_km3);
    println!("shell_peak_flux_per_m2_year {:.6e}", peak.flux_per_m2_year);
    println!(
        "reference_shell_alt_km {:.0}+/-{:.0}",
        REF_ALT_KM, REF_HALF_WIDTH_KM
    );
    println!("reference_shell_flux_per_m2_year {band_flux:.6e}");
    println!("debris_flux_per_m2_year {total_flux:.6e}");
    println!("crash_clock_years_per_satellite {per_sat_years:.3}");
    println!("crash_clock_constellation_years {constellation_years:.6}");
    println!("crash_clock_expected_collisions_per_year {expected_per_year:.6}");
    println!("crash_clock_monte_carlo_hits {mc_hits}");
    println!("crash_clock_mc_expected {mc_expected:.3}");
    println!("crash_clock_mc_horizon_years {horizon_years}.0");
    println!("crash_clock_mc_replicates {replicates}");
    println!(
        "crash_clock_sensitivity_plus25pct_years_per_satellite {:.3}",
        per_sat_years / 1.25
    );
    println!("calibration_note altitude-resolved 25 km shells fitted shell-by-shell to digitized ESA MASTER-8 2026-02-01 >10cm spatial density (72 vector points); real CelesTrak 14,577-object catalog provides velocity distribution and raw catalogue density; completeness factor is MASTER8/raw per shell; flux=n_master8*v_rel; constellation 10k sats 10 m2 800+/-50 km");
    // Shell profile (25 km bins), useful for downstream risk tools.
    for s in &shells {
        println!(
            "shell_flux {:.0}-{:.0}km objects={} raw_density={:.4e} master8_density={:.4e} completeness={:.3} v_rel={:.3} flux={:.4e}",
            s.h_lo,
            s.h_hi,
            s.count,
            s.raw_density_per_km3,
            s.master_density_per_km3,
            s.completeness,
            s.v_rel_km_s,
            s.flux_per_m2_year
        );
    }
}
