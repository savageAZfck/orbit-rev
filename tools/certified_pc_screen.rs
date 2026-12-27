// certified_pc_screen.rs - catalog-wide interval-certified Foster-Estes Pc screen.
//
// Pure Rust std only.  Compiled with:
//   rustc -O --edition 2021 tools/certified_pc_screen.rs -o build/certified_pc_screen
//
// What it does:
//   * Loads the real CelesTrak catalog snapshot (data/catalog,
//     data/debris_catalog, data/tle), deduplicates by NORAD catalog number,
//     and builds epoch positions with the same TLE mean-element -> Kepler
//     conversion used by tools/fmm_catalog.rs.
//   * Screens every unordered pair with a spatial hash at 50 km, matching the
//     operational catalog screen.
//   * For every screened pair, computes outward-rounded interval bounds
//     [pc_lo, pc_hi] on the full 2D Foster-Estes disk integral under a
//     declared isotropic TLE-epoch encounter-plane covariance
//     (sigma = 5000 m per axis, combined hard-body radius HBR = 5 m):
//         h(p) = |p - miss|^2 / (2 sigma^2)
//         Pc   = 1/(2 pi sigma^2) * integral_{disk HBR} exp(-h(p)) dA
//     On the disk of radius R around the origin, the miss distance from a
//     point in the disk lies in [max(0, d - R), d + R].  Because exp(-h) is
//     monotone in h, the disk integral is enclosed by
//         lo = R^2/(2 sigma^2) * exp(-(d + R)^2 / (2 sigma^2))
//         hi = R^2/(2 sigma^2) * exp(-(max(0, d - R))^2 / (2 sigma^2))
//     with all arithmetic in outward-rounded intervals (one-ulp rounding in
//     tools/interval.rs; exp carries an explicit rounding pad).
//   * Produces a fail-closed ranked top-K list: every listed pair's lower
//     bound must be >= every unlisted pair's upper bound, otherwise the tool
//     exits nonzero.
//
// Scope (honest limits):
//   * The covariance and HBR are declared model inputs, not fitted CDM
//     covariances.  The certified quantity is the Foster-Estes probability
//     for the declared encounter-plane model.
//   * Positions are the catalog epoch Kepler model evaluated in f64; their
//     f64 values are the exact point inputs to the interval computation.
//     Propagation uncertainty and TLE fit error are not part of the box.

mod interval;
#[path = "sha256.rs"]
mod sha256;

use interval::Iv;
use sha256::{hex, sha256};
use std::collections::HashMap;
use std::fs;
use std::path::Path;

const MU_EARTH_KM3_S2: f64 = 398600.4418;
const PI: f64 = std::f64::consts::PI;
const SCREEN_KM: f64 = 50.0;
const SIGMA_M: f64 = 5000.0; // declared isotropic TLE-epoch position sigma per axis
const HBR_M: f64 = 5.0; // combined hard-body radius
const TOP_K: usize = 16;

#[derive(Clone)]
struct CatalogObj {
    satnum: String,
    name: String,
    pos: [f64; 3],
}

fn kepler_position(a: f64, e: f64, inc: f64, raan: f64, argp: f64, m0: f64) -> [f64; 3] {
    let mut m = m0 % (2.0 * PI);
    if m < 0.0 {
        m += 2.0 * PI;
    }
    let mut ecc_anom = m;
    for _ in 0..12 {
        let f = ecc_anom - e * ecc_anom.sin() - m;
        let fp = 1.0 - e * ecc_anom.cos();
        ecc_anom -= f / fp;
    }
    let x_orb = a * (ecc_anom.cos() - e);
    let y_orb = a * (1.0 - e * e).sqrt() * ecc_anom.sin();
    let u = argp;
    let r = x_orb;
    let s = y_orb;
    let x = r * (raan.cos() * u.cos() - raan.sin() * u.sin() * inc.cos())
        - s * (raan.cos() * u.sin() + raan.sin() * u.cos() * inc.cos());
    let y = r * (raan.sin() * u.cos() + raan.cos() * u.sin() * inc.cos())
        + s * (raan.sin() * u.sin() - raan.cos() * u.cos() * inc.cos());
    let z = r * (u.sin() * inc.sin()) + s * (u.cos() * inc.sin());
    [x, y, z]
}

fn parse_tle_dir(dir: &str, out: &mut Vec<CatalogObj>) -> bool {
    let rd = match fs::read_dir(Path::new(dir)) {
        Ok(r) => r,
        Err(_) => return false,
    };
    let mut entries: Vec<_> = rd.flatten().map(|e| e.path()).collect();
    entries.sort();
    for path in entries {
        if !path.is_file() {
            continue;
        }
        let data = match fs::read_to_string(&path) {
            Ok(d) => d,
            Err(_) => continue,
        };
        let lines: Vec<&str> = data.lines().map(|l| l.trim_end_matches('\r')).collect();
        let mut i = 0;
        while i + 1 < lines.len() {
            if lines[i].starts_with("1 ") && lines[i + 1].starts_with("2 ") {
                let l1 = lines[i];
                let l2 = lines[i + 1];
                let mut name = String::new();
                if i > 0 && !lines[i - 1].starts_with("2 ") && !lines[i - 1].starts_with("1 ") {
                    name = lines[i - 1].trim().to_string();
                }
                let satnum = if l1.len() >= 7 { l1[2..7].trim().to_string() } else { String::new() };
                let b = l2.as_bytes();
                if b.len() >= 63 {
                    let inc: f64 = l2[8..16].trim().parse().unwrap_or(-1.0);
                    let raan: f64 = l2[17..25].trim().parse().unwrap_or(0.0);
                    let ecc_str = l2[26..33].trim();
                    let ecc: f64 = format!("0.{}", ecc_str).parse().unwrap_or(0.0);
                    let argp: f64 = l2[34..42].trim().parse().unwrap_or(0.0);
                    let m0: f64 = l2[43..51].trim().parse().unwrap_or(0.0);
                    let mm: f64 = l2[52..63].trim().parse().unwrap_or(0.0);
                    if inc >= 0.0 && mm > 0.0 {
                        let period = 86400.0 / mm;
                        let a = (MU_EARTH_KM3_S2 * (period / (2.0 * PI)).powi(2)).cbrt();
                        let p = kepler_position(
                            a,
                            ecc.min(0.9),
                            inc.to_radians(),
                            raan.to_radians(),
                            argp.to_radians(),
                            m0.to_radians(),
                        );
                        out.push(CatalogObj { satnum, name, pos: p });
                    }
                }
                i += 2;
            } else {
                i += 1;
            }
        }
    }
    true
}

fn spatial_screen(pos: &[[f64; 3]], threshold_km: f64) -> Vec<(usize, usize, f64)> {
    let cell_size = threshold_km.max(1.0);
    let mut grid: HashMap<(i64, i64, i64), Vec<usize>> = HashMap::new();
    let key = |p: [f64; 3]| -> (i64, i64, i64) {
        (
            (p[0] / cell_size).floor() as i64,
            (p[1] / cell_size).floor() as i64,
            (p[2] / cell_size).floor() as i64,
        )
    };
    let mut pairs = Vec::new();
    let th2 = threshold_km * threshold_km;
    for i in 0..pos.len() {
        let (cx, cy, cz) = key(pos[i]);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(bucket) = grid.get(&(cx + dx, cy + dy, cz + dz)) {
                        for &j in bucket {
                            if j >= i {
                                continue;
                            }
                            let ddx = pos[i][0] - pos[j][0];
                            let ddy = pos[i][1] - pos[j][1];
                            let ddz = pos[i][2] - pos[j][2];
                            let d2 = ddx * ddx + ddy * ddy + ddz * ddz;
                            if d2 <= th2 {
                                pairs.push((j, i, d2.sqrt()));
                            }
                        }
                    }
                }
            }
        }
        grid.entry((cx, cy, cz)).or_default().push(i);
    }
    pairs
}

/// Outward-rounded interval exp for finite inputs in [-745, 709].  The f64
/// exponential is widened by a relative 1e-13 pad and two extra ulps on each
/// side, which dominates standard libm exp error.
fn exp_bounds(x: f64) -> (f64, f64) {
    if x.is_nan() {
        return (f64::NAN, f64::NAN);
    }
    if x < -745.0 {
        return (0.0, f64::from_bits(1));
    }
    let v = x.exp();
    let pad = v.abs() * 1e-13 + f64::MIN_POSITIVE;
    let mut lo = v - pad;
    let mut hi = v + pad;
    for _ in 0..2 {
        lo = interval::next_down(lo);
        hi = interval::next_up(hi);
    }
    if lo < 0.0 {
        lo = 0.0;
    }
    (lo, hi)
}

struct PcBounds {
    miss_lo_km: f64,
    miss_hi_km: f64,
    pc_lo: f64,
    pc_hi: f64,
}

/// Validate a general 2x2 covariance model (positive definite).
fn validate_cov(cxx: f64, cyy: f64, cxy: f64) -> Result<(), String> {
    if !cxx.is_finite() || !cyy.is_finite() || !cxy.is_finite() {
        return Err("non-finite covariance".to_string());
    }
    let det = cxx * cyy - cxy * cxy;
    if !(cxx > 0.0 && cyy > 0.0 && det > 0.0) {
        return Err("covariance not positive definite".to_string());
    }
    Ok(())
}

/// Certified Foster-Estes disk-integral bounds for a pair at interval
/// distance `dist_km` under the declared isotropic covariance `sigma_m` and
/// hard-body radius `hbr_m`.
fn pc_bounds(dist_km: &Iv, sigma_m: f64, hbr_m: f64) -> Result<PcBounds, String> {
    if !(sigma_m.is_finite() && sigma_m > 0.0) {
        return Err("sigma must be finite and positive".to_string());
    }
    if !(hbr_m.is_finite() && hbr_m > 0.0) {
        return Err("hbr must be finite and positive".to_string());
    }
    validate_cov(sigma_m * sigma_m, sigma_m * sigma_m, 0.0)?;
    if !dist_km.ok() || dist_km.lo < 0.0 && dist_km.hi < 0.0 {
        return Err("invalid interval distance".to_string());
    }
    if !dist_km.lo.is_finite() || !dist_km.hi.is_finite() {
        return Err("non-finite distance".to_string());
    }
    // Distance interval in metres, outward-scaled by 1000.
    let dist_m = dist_km.scale(1000.0);
    if !dist_m.ok() || dist_m.lo < 0.0 {
        return Err("distance interval left nonnegative domain".to_string());
    }
    // Minimum and maximum Euclidean distance from the miss point to the disk.
    let d_min_lo = (dist_m.lo - hbr_m).max(0.0); // lower bound on min distance
    let d_max_hi = dist_m.hi + hbr_m; // upper bound on max distance
    let two_sigma2 = Iv::point(2.0 * sigma_m * sigma_m);
    // h_min_lower <= true min h over disk <= true max h over disk <= h_max_upper
    let h_min_iv = Iv::point(d_min_lo).sqr().div(two_sigma2);
    let h_max_iv = Iv::point(d_max_hi).sqr().div(two_sigma2);
    let h_min_lower = if h_min_iv.lo < 0.0 { 0.0 } else { h_min_iv.lo };
    let h_max_upper = h_max_iv.hi;
    if !h_min_lower.is_finite() || !h_max_lower_ok(h_max_upper) {
        return Err("non-finite exponent bound".to_string());
    }
    // C = R^2 / (2 sigma^2), interval.
    let c_iv = Iv::point(hbr_m).sqr().div(two_sigma2);
    if !c_iv.ok() || c_iv.lo < 0.0 {
        return Err("invalid leading coefficient".to_string());
    }
    // exp(-h) enclose: min exponent -h_max_upper -> lower exp; max -h_min_lower -> upper exp.
    let (exp_lo_raw, _) = exp_bounds(-h_max_upper);
    let (_, exp_hi_raw) = exp_bounds(-h_min_lower);
    let pc_lo_iv = Iv::point(c_iv.lo).mul(Iv::point(exp_lo_raw));
    let pc_hi_iv = Iv::point(c_iv.hi).mul(Iv::point(exp_hi_raw));
    let mut pc_lo = if pc_lo_iv.lo < 0.0 { 0.0 } else { pc_lo_iv.lo };
    let mut pc_hi = pc_hi_iv.hi;
    if pc_hi > 1.0 {
        pc_hi = 1.0;
    }
    if pc_lo > pc_hi {
        // Never hide a broken enclosure: widen conservatively and let caller
        // still treat the result as an enclosure.
        pc_lo = 0.0;
        pc_hi = pc_hi.max(1.0);
    }
    if !pc_lo.is_finite() || !pc_hi.is_finite() || pc_lo < 0.0 || pc_hi > 1.0 || pc_lo > pc_hi {
        return Err("non-finite or inverted Pc interval".to_string());
    }
    let _ = (exp_lo_raw, exp_hi_raw);
    Ok(PcBounds {
        miss_lo_km: dist_km.lo,
        miss_hi_km: dist_km.hi,
        pc_lo,
        pc_hi,
    })
}

fn h_max_lower_ok(x: f64) -> bool {
    x.is_finite() && x >= 0.0
}

#[derive(Clone)]
struct PairBounds {
    i: usize,
    j: usize,
    miss_lo: f64,
    miss_hi: f64,
    pc_lo: f64,
    pc_hi: f64,
}

fn fmt_ppm(x: f64, upward: bool) -> String {
    // 9 decimal places, rounded in the requested direction by 1 ppm ulp.
    let scaled = x * 1_000_000.0;
    let eps = scaled.abs() * 1e-12 + 1e-12;
    let v = if upward { scaled + eps } else { scaled - eps };
    let v = v.max(0.0);
    format!("{:.9}", v)
}

fn fmt_km_lo(x: f64) -> String {
    let eps = x.abs() * 1e-12 + 1e-12;
    format!("{:.6}", (x - eps).max(0.0))
}
fn fmt_km_hi(x: f64) -> String {
    let eps = x.abs() * 1e-12 + 1e-12;
    format!("{:.6}", x + eps)
}

fn pair_digest(pairs: &[PairBounds], objs: &[CatalogObj]) -> String {
    let mut buf = String::new();
    for p in pairs {
        buf.push_str(&format!(
            "{} {} {} {} {} {:.17e} {:.17e}\n",
            p.i, p.j, objs[p.i].satnum, objs[p.j].satnum, p.miss_lo, p.pc_lo, p.pc_hi
        ));
    }
    hex(&sha256(buf.as_bytes()))
}

fn main() {
    let tle_dirs = ["data/catalog", "data/debris_catalog", "data/tle"];
    let mut raw_objs = Vec::new();
    let mut dirs_used = Vec::new();
    for d in tle_dirs {
        let before = raw_objs.len();
        if parse_tle_dir(d, &mut raw_objs) {
            dirs_used.push(format!("{}({})", d, raw_objs.len().saturating_sub(before)));
        }
    }
    if raw_objs.is_empty() {
        eprintln!("FAIL: no catalog TLEs loaded (run from repository root)");
        std::process::exit(1);
    }
    let raw_count = raw_objs.len();
    let mut seen: HashMap<String, ()> = HashMap::new();
    let mut objs: Vec<CatalogObj> = Vec::with_capacity(raw_count);
    let mut duplicates = 0usize;
    for o in raw_objs {
        if !o.satnum.is_empty() {
            if seen.contains_key(&o.satnum) {
                duplicates += 1;
                continue;
            }
            seen.insert(o.satnum.clone(), ());
        }
        objs.push(o);
    }
    let pos: Vec<[f64; 3]> = objs.iter().map(|o| o.pos).collect();
    let mut pairs = spatial_screen(&pos, SCREEN_KM);
    pairs.sort_by(|a, b| {
        a.2.partial_cmp(&b.2)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(a.0.cmp(&b.0))
            .then(a.1.cmp(&b.1))
    });

    let mut bounds: Vec<PairBounds> = Vec::with_capacity(pairs.len());
    let mut sum_lo = Iv::zero();
    let mut sum_hi = Iv::zero();
    for &(i, j, _) in &pairs {
        // Interval Euclidean distance in km from exact f64 point coordinates.
        let dx = Iv::point(pos[j][0]).sub(Iv::point(pos[i][0]));
        let dy = Iv::point(pos[j][1]).sub(Iv::point(pos[i][1]));
        let dz = Iv::point(pos[j][2]).sub(Iv::point(pos[i][2]));
        let dist_km = dx.sqr().add(dy.sqr()).add(dz.sqr()).sqrt();
        match pc_bounds(&dist_km, SIGMA_M, HBR_M) {
            Ok(b) => {
                bounds.push(PairBounds {
                    i,
                    j,
                    miss_lo: b.miss_lo_km,
                    miss_hi: b.miss_hi_km,
                    pc_lo: b.pc_lo,
                    pc_hi: b.pc_hi,
                });
                sum_lo = sum_lo.add(Iv::point(b.pc_lo));
                sum_hi = sum_hi.add(Iv::point(b.pc_hi));
            }
            Err(e) => {
                eprintln!("FAIL: pair ({}, {}) Pc enclosure failed: {}", i, j, e);
                std::process::exit(1);
            }
        }
    }

    // Negative controls (fail-closed validation paths).
    let invalid_cov_rejected =
        validate_cov(1.0, 1.0, 2.0).is_err() && validate_cov(f64::NAN, 1.0, 0.0).is_err();
    let negative_hbr_rejected = pc_bounds(&Iv::point(10.0), SIGMA_M, -5.0).is_err();
    let bad_sigma_rejected = pc_bounds(&Iv::point(10.0), -1.0, HBR_M).is_err();
    let nan_dist_rejected = pc_bounds(&Iv::nan(), SIGMA_M, HBR_M).is_err()
        && pc_bounds(&Iv::raw(1.0, 0.0), SIGMA_M, HBR_M).is_err();
    let zero_hbr_rejected = pc_bounds(&Iv::point(10.0), SIGMA_M, 0.0).is_err();
    let negatives_ok = invalid_cov_rejected
        && negative_hbr_rejected
        && bad_sigma_rejected
        && nan_dist_rejected
        && zero_hbr_rejected;

    // Rank by certified upper bound (descending), deterministic tie-break.
    let mut ranked: Vec<usize> = (0..bounds.len()).collect();
    ranked.sort_by(|&a, &b| {
        bounds[b]
            .pc_hi
            .partial_cmp(&bounds[a].pc_hi)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(bounds[a].miss_hi.partial_cmp(&bounds[b].miss_hi).unwrap_or(std::cmp::Ordering::Equal))
            .then(bounds[a].i.cmp(&bounds[b].i))
            .then(bounds[a].j.cmp(&bounds[b].j))
    });
    let k = TOP_K.min(ranked.len());
    // Fail-closed top-K set certification: every listed pair lower bound must
    // be >= every unlisted pair upper bound.
    let mut topk_separated = true;
    if k > 0 {
        let max_outside = ranked[k..]
            .iter()
            .map(|&idx| bounds[idx].pc_hi)
            .fold(0.0f64, f64::max);
        let min_inside = ranked[..k]
            .iter()
            .map(|&idx| bounds[idx].pc_lo)
            .fold(1.0f64, f64::min);
        topk_separated = min_inside >= max_outside;
    }

    let pairs_digest = pair_digest(&bounds, &objs);
    let mut top_buf = String::new();
    for (r, &idx) in ranked[..k].iter().enumerate() {
        let p = &bounds[idx];
        top_buf.push_str(&format!(
            "rank {} pair {} {} sat{} {} sat{} {} miss_km {} pc_ppm {} {}\n",
            r + 1,
            p.i,
            p.j,
            objs[p.i].satnum,
            objs[p.j].satnum,
            objs[p.i].name,
            objs[p.j].name,
            fmt_km_lo(p.miss_lo),
            fmt_ppm(p.pc_lo, false),
            fmt_ppm(p.pc_hi, true)
        ));
    }
    let top_digest = hex(&sha256(top_buf.as_bytes()));

    println!("pc_screen_model declared_isotropic_tle_epoch_encounter_covariance");
    println!("pc_screen_method outward_interval_foster_estes_disk_integral_bounds");
    println!("pc_screen_scope declared_covariance_and_hbr_not_fitted_cdm; positions_are_catalog_epoch_kepler_f64_point_inputs");
    println!("pc_screen_interval_rounding one_ulp_outward_after_RN_exp_relative_pad_1e-13");
    println!("pc_screen_catalog_source {}", dirs_used.join("+"));
    println!("pc_screen_catalog_raw_tles {}", raw_count);
    println!("pc_screen_catalog_duplicates_skipped {}", duplicates);
    println!("pc_screen_catalog_objects {}", objs.len());
    println!("pc_screen_threshold_km {:.1}", SCREEN_KM);
    println!("pc_screen_covariance_sigma_m {:.1}", SIGMA_M);
    println!("pc_screen_hbr_m {:.1}", HBR_M);
    println!("pc_screen_pairs {}", bounds.len());
    println!("pc_screen_total_pc_ppm_lo {}", fmt_ppm(sum_lo.lo, false));
    println!("pc_screen_total_pc_ppm_hi {}", fmt_ppm(sum_hi.hi, true));
    println!("pc_screen_pairs_digest {}", pairs_digest);
    println!("pc_screen_interval_order_valid {}", if bounds.iter().all(|b| b.pc_lo >= 0.0 && b.pc_lo <= b.pc_hi && b.pc_hi <= 1.0) { 1 } else { 0 });
    println!("pc_screen_invalid_cov_rejected {}", if invalid_cov_rejected { 1 } else { 0 });
    println!("pc_screen_negative_hbr_rejected {}", if negative_hbr_rejected { 1 } else { 0 });
    println!("pc_screen_bad_sigma_rejected {}", if bad_sigma_rejected { 1 } else { 0 });
    println!("pc_screen_nan_distance_rejected {}", if nan_dist_rejected { 1 } else { 0 });
    println!("pc_screen_zero_hbr_rejected {}", if zero_hbr_rejected { 1 } else { 0 });
    println!("pc_screen_topk {}", k);
    println!("pc_screen_topk_separated {}", if topk_separated { 1 } else { 0 });
    println!("pc_screen_topk_digest {}", top_digest);
    for (r, &idx) in ranked[..k].iter().enumerate() {
        let p = &bounds[idx];
        println!(
            "pc_screen_rank {} pair {} {} satA {} satB {} nameA {:?} nameB {:?} miss_km_lo {} miss_km_hi {} pc_ppm_lo {} pc_ppm_hi {}",
            r + 1,
            p.i,
            p.j,
            objs[p.i].satnum,
            objs[p.j].satnum,
            objs[p.i].name,
            objs[p.j].name,
            fmt_km_lo(p.miss_lo),
            fmt_km_hi(p.miss_hi),
            fmt_ppm(p.pc_lo, false),
            fmt_ppm(p.pc_hi, true)
        );
    }

    let order_valid = bounds.iter().all(|b| b.pc_lo >= 0.0 && b.pc_lo <= b.pc_hi && b.pc_hi <= 1.0);
    let ok = negatives_ok
        && order_valid
        && bounds.len() > 0
        && k > 0
        && topk_separated
        && sum_lo.lo <= sum_hi.hi;
    if ok {
        println!("pc_screen_result ok");
    } else {
        println!("pc_screen_result fail");
        std::process::exit(1);
    }
}
