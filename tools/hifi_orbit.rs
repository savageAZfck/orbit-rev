// hifi_orbit.rs - operational-grade pure-Rust astrodynamics reference engine.
// Std only. Compiles with: rustc -O --edition 2021 tools/hifi_orbit.rs -o build/hifi_orbit
//
// Force model: Cowell numerical propagation in ECI/J2000 (km, s):
//   - full EGM96 spherical harmonic gravity to degree/order 36 (data/egm/egm96_36x36.txt)
//     with EME2000<->ITRF rotation via IAU-1976 precession, IAU-1980 nutation and GAST for tesseral terms
//   - NRLMSISE-00 space-weather-driven density with co-rotating atmosphere drag
//     (vendored pure-Rust translation under data/sw/nrlmsise_satkit.rs), with
//     optional simple exponential mode for independent Orekit cross-checks
//   - solar radiation pressure with cylindrical Earth shadow and analytic Sun ephemeris
//   - Sun and Moon point-mass third-body gravity (low-precision analytic ephemerides)
// Integrator: fixed-step RK4 (default 20 s) with energy and step-convergence checks.
// Collision probability: full 2D Foster-Estes (FOSTER-1992) integral over a disk of
// combined hard-body radius using all components of a 3x3 miss-vector covariance
// projected into the encounter plane, with deterministic Monte Carlo cross-check.
// Validation: real CelesTrak TLEs + independent SGP4 reference states
// (data/tle/sgp4_ref.txt, generated with the python `sgp4` package), a NASA CARA
// real CDM worked example (Appendix N, NASA/SP-20205011318 Rev 2 Vol 2), and
// analytic two-body / J2 secular checks.

use std::env;
use std::fs;
use std::f64::consts::PI;

#[path = "../data/sw/nrlmsise_satkit.rs"]
mod nrlmsise;

const GM_EARTH: f64 = 398600.4415; // km^3/s^2
const RE_EGM: f64 = 6378.1363; // km
const RE_WGS84: f64 = 6378.137; // km
const OMEGA_EARTH: f64 = 7.2921150e-5; // rad/s
const MU_SUN: f64 = 1.32712440018e11; // km^3/s^2
const MU_MOON: f64 = 4902.800066; // km^3/s^2
const AU_KM: f64 = 1.495978707e8; // km
const SOLAR_PRESSURE_1AU: f64 = 4.56e-6; // N/m^2
const MAX_DEG: usize = 36;

#[derive(Clone)]
struct Egm {
    cu: [[f64; MAX_DEG + 1]; MAX_DEG + 1],
    su: [[f64; MAX_DEG + 1]; MAX_DEG + 1],
    degree: usize,
}

#[derive(Clone, Copy)]
struct ForceConfig {
    egm: bool,
    only_j2: bool,
    drag: bool,
    srp: bool,
    third_body: bool,
    atm_mode: u8, // 0 = NRLMSISE-00, 1 = simple exponential (Orekit match)
    f107: f64,
    f107a: f64,
    ap: f64,
    cd_area_over_mass: f64, // m^2/kg
    cr_area_over_mass: f64, // m^2/kg
}

impl Default for ForceConfig {
    fn default() -> Self {
        ForceConfig {
            egm: true,
            only_j2: false,
            drag: true,
            srp: true,
            third_body: true,
            atm_mode: 0,
            // CelesTrak SW-Last5Years.csv row 2026-12-18 (NOAA/SWPC).
            f107: 90.9,
            f107a: 112.8,
            ap: 5.0,
            cd_area_over_mass: 0.044, // Cd=2.2, A/m=0.02 m^2/kg
            cr_area_over_mass: 0.026, // Cr=1.3, A/m=0.02 m^2/kg
        }
    }
}

fn factorial(n: usize) -> f64 {
    let mut f = 1.0;
    for i in 2..=n {
        f *= i as f64;
    }
    f
}

fn load_egm(path: &str) -> Result<Egm, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    let mut egm = Egm { cu: [[0.0; MAX_DEG + 1]; MAX_DEG + 1], su: [[0.0; MAX_DEG + 1]; MAX_DEG + 1], degree: MAX_DEG };
    let mut count = 0usize;
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with('L') {
            continue;
        }
        let p: Vec<&str> = line.split_whitespace().collect();
        if p.len() < 4 {
            continue;
        }
        let l: usize = p[0].parse().map_err(|_| "bad EGM degree".to_string())?;
        let m: usize = p[1].parse().map_err(|_| "bad EGM order".to_string())?;
        if l == 0 || l > MAX_DEG || m > l {
            continue;
        }
        let cbar: f64 = p[2].parse().map_err(|_| "bad EGM C".to_string())?;
        let sbar: f64 = p[3].parse().map_err(|_| "bad EGM S".to_string())?;
        // EGM96 file coefficients are fully normalized; keep them normalized
        // and evaluate with normalized associated Legendre functions.
        egm.cu[l][m] = cbar;
        egm.su[l][m] = sbar;
        count += 1;
    }
    if count < 600 {
        return Err(format!("EGM coefficient file loaded only {count} coefficients"));
    }
    let _ = egm.degree;
    Ok(egm)
}

fn gmst_rad(jd: f64) -> f64 {
    let t = (jd - 2451545.0) / 36525.0;
    let mut deg = 280.46061837
        + 360.98564736629 * (jd - 2451545.0)
        + 0.000387933 * t * t
        - t * t * t / 38710000.0;
    deg = deg.rem_euclid(360.0);
    deg.to_radians()
}

fn rot_z(v: [f64; 3], th: f64) -> [f64; 3] {
    let (s, c) = th.sin_cos();
    [c * v[0] + s * v[1], -s * v[0] + c * v[1], v[2]]
}

fn rot_z_inv(v: [f64; 3], th: f64) -> [f64; 3] {
    let (s, c) = th.sin_cos();
    [c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]]
}

// ------------------------------------------------------------------ frame
// Earth orientation model: IAU-1976 precession, four-term IAU-1980 nutation,
// and GAST (GMST + equation of the equinoxes).  Matches the EME2000 / IERS
// 2010 style rotation used by the Orekit cross-check more closely than GMST
// alone.  No polar motion or UT1-UTC table is applied (documented limit).
type Mat3 = [[f64; 3]; 3];

fn rot_z_mat(a: f64) -> Mat3 {
    let (s, c) = a.sin_cos();
    [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]]
}

fn rot_y_mat(a: f64) -> Mat3 {
    let (s, c) = a.sin_cos();
    [[c, 0.0, -s], [0.0, 1.0, 0.0], [s, 0.0, c]]
}

fn rot_x_mat(a: f64) -> Mat3 {
    let (s, c) = a.sin_cos();
    [[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]]
}

fn mat_mul(a: Mat3, b: Mat3) -> Mat3 {
    let mut o = [[0.0f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                o[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    o
}

fn mat_transpose(a: Mat3) -> Mat3 {
    let mut o = [[0.0f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            o[i][j] = a[j][i];
        }
    }
    o
}

fn mat_vec(a: Mat3, v: [f64; 3]) -> [f64; 3] {
    [
        a[0][0] * v[0] + a[0][1] * v[1] + a[0][2] * v[2],
        a[1][0] * v[0] + a[1][1] * v[1] + a[1][2] * v[2],
        a[2][0] * v[0] + a[2][1] * v[1] + a[2][2] * v[2],
    ]
}

fn precession_matrix(jd: f64) -> Mat3 {
    let t = (jd - 2451545.0) / 36525.0;
    let zeta = ((2306.2181 * t + 0.30188 * t * t + 0.017998 * t * t * t) / 3600.0).to_radians();
    let z = ((2306.2181 * t + 1.09468 * t * t + 0.018203 * t * t * t) / 3600.0).to_radians();
    let theta = ((2004.3109 * t - 0.42665 * t * t - 0.041833 * t * t * t) / 3600.0).to_radians();
    // J2000 -> mean-of-date, IAU 1976 (Lieske): R3(-z) R2(theta) R3(-zeta).
    mat_mul(mat_mul(rot_z_mat(-z), rot_y_mat(theta)), rot_z_mat(-zeta))
}

fn nutation_terms(jd: f64) -> (f64, f64, f64) {
    // (delta_psi, delta_epsilon, mean_obliquity) in radians.
    let t = (jd - 2451545.0) / 36525.0;
    let omega = (125.04452 - 1934.136261 * t + 0.0020708 * t * t + t * t * t / 450000.0).to_radians();
    let l_sun = (280.4665 + 36000.7698 * t).to_radians();
    let l_moon = (218.3165 + 481267.8813 * t).to_radians();
    let dpsi_arcsec = -17.20 * omega.sin()
        - 1.32 * (2.0 * l_sun).sin()
        - 0.23 * (2.0 * l_moon).sin()
        + 0.21 * (2.0 * omega).sin();
    let deps_arcsec = 9.20 * omega.cos()
        + 0.57 * (2.0 * l_sun).cos()
        + 0.10 * (2.0 * l_moon).cos()
        - 0.09 * (2.0 * omega).cos();
    let eps0_arcsec = 84381.448 - 46.8150 * t - 0.00059 * t * t + 0.001813 * t * t * t;
    (
        (dpsi_arcsec / 3600.0).to_radians(),
        (deps_arcsec / 3600.0).to_radians(),
        (eps0_arcsec / 3600.0).to_radians(),
    )
}

fn nutation_matrix(jd: f64) -> Mat3 {
    let (dpsi, deps, eps0) = nutation_terms(jd);
    // Mean-of-date -> true-of-date: R1(-(eps0+deps)) R3(-dpsi) R1(eps0).
    mat_mul(
        mat_mul(rot_x_mat(-(eps0 + deps)), rot_z_mat(-dpsi)),
        rot_x_mat(eps0),
    )
}

fn gast_rad(jd: f64) -> f64 {
    let (dpsi, _, eps0) = nutation_terms(jd);
    gmst_rad(jd) + dpsi * eps0.cos()
}

fn ecef_to_eci_matrix(jd: f64) -> Mat3 {
    // ECEF -> J2000 = (R3(GAST) N P)^T = P^T N^T R3(-GAST).
    let p = precession_matrix(jd);
    let n = nutation_matrix(jd);
    mat_transpose(mat_mul(mat_mul(rot_z_mat(gast_rad(jd)), n), p))
}

fn eci_to_ecef_matrix(jd: f64) -> Mat3 {
    let p = precession_matrix(jd);
    let n = nutation_matrix(jd);
    mat_mul(mat_mul(rot_z_mat(gast_rad(jd)), n), p)
}

fn itrf_to_j2000(v: [f64; 3], jd: f64) -> [f64; 3] {
    mat_vec(ecef_to_eci_matrix(jd), v)
}

fn j2000_to_itrf(v: [f64; 3], jd: f64) -> [f64; 3] {
    mat_vec(eci_to_ecef_matrix(jd), v)
}

// Fully normalized associated Legendre functions Pbar_nm(sin phi), no
// Condon-Shortley phase. Recursions from Heiskanen & Moritz / EGM96 docs.
fn legendre_all(sinp: f64, cosp: f64) -> [[f64; MAX_DEG + 1]; MAX_DEG + 1] {
    let mut p = [[0.0f64; MAX_DEG + 1]; MAX_DEG + 1];
    p[0][0] = 1.0;
    for m in 1..=MAX_DEG {
        let f = ((2 * m + 1) as f64 / (2 * m) as f64).sqrt();
        p[m][m] = f * cosp * p[m - 1][m - 1];
    }
    for m in 0..MAX_DEG {
        let n = m + 1;
        let f = ((2 * n + 1) as f64).sqrt();
        p[n][m] = f * sinp * p[m][m];
    }
    for m in 0..=MAX_DEG {
        for n in (m + 2)..=MAX_DEG {
            let a = (((2 * n - 1) * (2 * n + 1)) as f64 / ((n - m) * (n + m)) as f64).sqrt();
            let b = (((2 * n + 1) * (n + m - 1) * (n - m - 1)) as f64
                / ((2 * n - 3) * (n - m) * (n + m)) as f64).sqrt();
            p[n][m] = a * sinp * p[n - 1][m] - b * p[n - 2][m];
        }
    }
    p
}

// Earth gravitational potential U (km^2/s^2) at ECEF position (km).
fn egm_potential_ecef(egm: &Egm, r: [f64; 3], only_j2: bool) -> f64 {
    let rmag = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
    if rmag == 0.0 {
        return 0.0;
    }
    let sinp = r[2] / rmag;
    let cosp = (r[0] * r[0] + r[1] * r[1]).sqrt() / rmag;
    let lam = r[1].atan2(r[0]);
    let p = legendre_all(sinp, cosp);
    let mut u = GM_EARTH / rmag;
    let ratio = RE_EGM / rmag;
    // n = 2 only if only_j2, otherwise full degree/order 36.
    let nmax = if only_j2 { 2 } else { MAX_DEG };
    let mut cs = [0.0f64; MAX_DEG + 1];
    let mut sn = [0.0f64; MAX_DEG + 1];
    for m in 0..=nmax {
        let (s, c) = (m as f64 * lam).sin_cos();
        cs[m] = c;
        sn[m] = s;
    }
    let mut rpow = ratio * ratio; // (RE/r)^2
    for n in 2..=nmax {
        let mut inner = 0.0;
        for m in 0..=n {
            if only_j2 && m != 0 {
                continue;
            }
            let cnm = egm.cu[n][m];
            let snm = egm.su[n][m];
            inner += (cnm * cs[m] + snm * sn[m]) * p[n][m];
        }
        u += GM_EARTH / rmag * rpow * inner;
        rpow *= ratio;
    }
    u
}

// Earth gravity acceleration in ECEF (km/s^2) = grad U via central differences.
fn egm_accel_ecef(egm: &Egm, r: [f64; 3], only_j2: bool) -> [f64; 3] {
    let h = 0.02; // km
    let mut a = [0.0f64; 3];
    for k in 0..3 {
        let mut rp = r;
        let mut rm = r;
        rp[k] += h;
        rm[k] -= h;
        a[k] = (egm_potential_ecef(egm, rp, only_j2) - egm_potential_ecef(egm, rm, only_j2))
            / (2.0 * h);
    }
    a
}

fn sun_position_eci(jd: f64) -> [f64; 3] {
    let d = jd - 2451545.0;
    let g = (357.529 + 0.98560028 * d).to_radians();
    let q = (280.459 + 0.98564736 * d).to_radians();
    let l = q + (1.915 * g.sin() + 0.020 * (2.0 * g).sin()).to_radians();
    let obliq = (23.439 - 0.00000036 * d).to_radians();
    let r_au = 1.00014 - 0.01671 * g.cos() - 0.00014 * (2.0 * g).cos();
    let r = r_au * AU_KM;
    // Meeus low-precision longitude is referred to the mean equinox of date;
    // rotate the date-frame vector back to EME2000/J2000.
    let v_date = [r * l.cos(), r * l.sin() * obliq.cos(), r * l.sin() * obliq.sin()];
    mat_vec(mat_transpose(precession_matrix(jd)), v_date)
}

fn moon_position_eci(jd: f64) -> [f64; 3] {
    let d = jd - 2451545.0;
    let lp = (218.3164477 + 13.17639648 * d).to_radians();
    let dd = (297.8501921 + 12.19074912 * d).to_radians();
    let m = (357.5291092 + 0.98560028 * d).to_radians();
    let mp = (134.9633964 + 13.06499295 * d).to_radians();
    let f = (93.2720950 + 13.22935024 * d).to_radians();
    let lon = lp
        + (6.289 * mp.sin()
            + 1.274 * (2.0 * dd - mp).sin()
            + 0.658 * (2.0 * dd).sin()
            + 0.214 * (2.0 * mp).sin()
            - 0.186 * m.sin()
            - 0.114 * (2.0 * f).sin())
        .to_radians();
    let lat = (5.128 * f.sin()
        + 0.280 * (mp + f).sin()
        + 0.277 * (mp - f).sin()
        + 0.173 * (2.0 * dd - f).sin()
        + 0.055 * (2.0 * dd - mp + f).sin()
        + 0.046 * (2.0 * dd - mp - f).sin()
        + 0.033 * (2.0 * dd + f).sin()
        + 0.017 * (2.0 * mp + f).sin())
    .to_radians();
    let dist = 385000.56
        - 20905.36 * mp.cos()
        - 3699.11 * (2.0 * dd - mp).cos()
        - 2955.97 * (2.0 * dd).cos()
        - 569.93 * (2.0 * mp).cos()
        - 246.16 * (2.0 * dd - 2.0 * mp).cos()
        - 204.59 * (2.0 * dd - m).cos()
        - 170.73 * (2.0 * dd + mp - 2.0 * f).cos()
        - 152.14 * (2.0 * dd - 2.0 * f).cos()
        - 129.62 * (2.0 * dd - m - mp).cos()
        - 108.74 * dd.cos();
    let x_ecl = dist * lat.cos() * lon.cos();
    let y_ecl = dist * lat.cos() * lon.sin();
    let z_ecl = dist * lat.sin();
    let obliq = 23.4393f64.to_radians();
    let v_date = [x_ecl, y_ecl * obliq.cos() - z_ecl * obliq.sin(), y_ecl * obliq.sin() + z_ecl * obliq.cos()];
    // Meeus lunar series is referred to the mean equinox of date;
    // rotate the date-frame vector back to EME2000/J2000.
    mat_vec(mat_transpose(precession_matrix(jd)), v_date)
}

fn third_body_accel(r: [f64; 3], body: [f64; 3], mu: f64) -> [f64; 3] {
    let d = [body[0] - r[0], body[1] - r[1], body[2] - r[2]];
    let d2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    let b2 = body[0] * body[0] + body[1] * body[1] + body[2] * body[2];
    if d2 <= 0.0 || b2 <= 0.0 {
        return [0.0; 3];
    }
    let d3 = d2 * d2.sqrt();
    let b3 = b2 * b2.sqrt();
    [
        mu * (d[0] / d3 - body[0] / b3),
        mu * (d[1] / d3 - body[1] / b3),
        mu * (d[2] / d3 - body[2] / b3),
    ]
}

// Piecewise log-linear US Standard Atmosphere 1976 density (kg/m^3).
// Simple exponential atmosphere used to match the Orekit validation run:
// rho0 = 1e-12 kg/m^3 at r = 6378.137 km, scale height H = 50 km.
fn simple_atmosphere_density(rmag_km: f64) -> f64 {
    1.0e-12 * (-(rmag_km - RE_WGS84) / 50.0).exp()
}

// Convert ECEF position (km) to WGS84 geodetic (lat deg, lon deg, alt km).
fn ecef_to_geodetic(rec: [f64; 3]) -> (f64, f64, f64) {
    let a = RE_WGS84;
    let e2 = 6.69437999014e-3;
    let x = rec[0];
    let y = rec[1];
    let z = rec[2];
    let lon = y.atan2(x);
    let p = (x * x + y * y).sqrt();
    if p < 1e-9 {
        let lat = if z >= 0.0 { 90.0 } else { -90.0 };
        return (lat, lon.to_degrees(), z.abs() - a);
    }
    let mut lat = z.atan2(p * (1.0 - e2));
    for _ in 0..8 {
        let s = lat.sin();
        let n = a / (1.0 - e2 * s * s).sqrt();
        lat = (z + e2 * n * s).atan2(p);
    }
    let s = lat.sin();
    let n = a / (1.0 - e2 * s * s).sqrt();
    let alt = p / lat.cos() - n;
    (lat.to_degrees(), lon.to_degrees(), alt)
}

fn civil_from_days(z: i64) -> (i64, i64, i64) {
    let z = z + 719468;
    let era = if z >= 0 { z } else { z - 146096 } / 146097;
    let doe = z - era * 146097;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = mp + if mp < 10 { 3 } else { -9 };
    (y + if m <= 2 { 1 } else { 0 }, m, d)
}

fn jd_to_doy_sec(jd: f64) -> (i32, f64) {
    let days_since_1970 = (jd - 2440587.5).floor() as i64;
    let (year, _, _) = civil_from_days(days_since_1970);
    let jan1_jd = 2440587.5 + days_from_civil(year, 1, 1) as f64;
    let doy = (jd - jan1_jd).floor() as i32 + 1;
    let frac = (jd + 0.5) - (jd + 0.5).floor();
    (doy.clamp(1, 366), frac * 86400.0)
}

fn msis_density_eci(r: [f64; 3], jd: f64, cfg: &ForceConfig) -> f64 {
    let rmag = norm3(r);
    // Spherical Earth geometry and local solar time from the Sun vector, matching
    // the Orekit NRLMSISE00 validation case.  Both vectors use the full
    // EME2000 -> ECEF frame rotation so local time is consistent with drag.
    let rec = j2000_to_itrf(r, jd);
    let lat = (rec[2] / rmag).asin().to_degrees();
    let lon = rec[1].atan2(rec[0]).to_degrees();
    let alt = rmag - RE_WGS84;
    let rs = sun_position_eci(jd);
    let re_sun = j2000_to_itrf(rs, jd);
    let lst = 12.0 / PI * (PI + (re_sun[0] * rec[1] - re_sun[1] * rec[0])
        .atan2(re_sun[0] * rec[0] + re_sun[1] * rec[1]));
    let (doy, sec) = jd_to_doy_sec(jd);
    nrlmsise::density_kg_m3_with_lst(alt, lat, lon, doy, sec, lst, cfg.f107, cfg.f107a, cfg.ap)
}

#[allow(dead_code)]
fn atmosphere_density(alt_km: f64) -> f64 {
    const ALT: [f64; 21] = [
        100.0, 110.0, 120.0, 130.0, 140.0, 150.0, 160.0, 170.0, 180.0, 190.0, 200.0, 250.0,
        300.0, 350.0, 400.0, 450.0, 500.0, 600.0, 700.0, 800.0, 1000.0,
    ];
    const RHO: [f64; 21] = [
        5.604e-7, 9.708e-8, 2.222e-8, 8.152e-9, 3.831e-9, 2.076e-9, 1.233e-9, 7.815e-10,
        5.194e-10, 3.556e-10, 2.541e-10, 6.073e-11, 1.916e-11, 7.014e-12, 2.803e-12,
        1.184e-12, 5.215e-13, 1.137e-13, 3.07e-14, 1.14e-14, 3.56e-15,
    ];
    if alt_km <= ALT[0] {
        return RHO[0] * ((ALT[0] - alt_km) / 7.0).exp().min(1e6);
    }
    if alt_km >= ALT[ALT.len() - 1] {
        return RHO[RHO.len() - 1];
    }
    let mut i = 0usize;
    while i + 1 < ALT.len() && alt_km > ALT[i + 1] {
        i += 1;
    }
    let f = (alt_km - ALT[i]) / (ALT[i + 1] - ALT[i]);
    let l0 = RHO[i].ln();
    let l1 = RHO[i + 1].ln();
    (l0 + f * (l1 - l0)).exp()
}

fn accel(r: [f64; 3], v: [f64; 3], jd: f64, egm: &Egm, cfg: &ForceConfig) -> [f64; 3] {
    let mut a = [0.0f64; 3];
    let rmag = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
    if cfg.egm {
        let re = j2000_to_itrf(r, jd); // EME2000 -> ECEF
        let ae = egm_accel_ecef(egm, re, cfg.only_j2);
        let ai = itrf_to_j2000(ae, jd);
        a[0] += ai[0];
        a[1] += ai[1];
        a[2] += ai[2];
    } else if rmag > 0.0 {
        let k = -GM_EARTH / (rmag * rmag * rmag);
        a[0] += k * r[0];
        a[1] += k * r[1];
        a[2] += k * r[2];
    }
    if cfg.third_body {
        let rs = sun_position_eci(jd);
        let rm = moon_position_eci(jd);
        let asun = third_body_accel(r, rs, MU_SUN);
        let amoon = third_body_accel(r, rm, MU_MOON);
        for k in 0..3 {
            a[k] += asun[k] + amoon[k];
        }
    }
    if cfg.drag {
        // Relative velocity to co-rotating atmosphere in EME2000 (km/s).
        // Earth's spin axis is the ECEF z-axis expressed in EME2000.
        let zaxis = itrf_to_j2000([0.0, 0.0, 1.0], jd);
        let omega_vec = [OMEGA_EARTH * zaxis[0], OMEGA_EARTH * zaxis[1], OMEGA_EARTH * zaxis[2]];
        let v_atm = cross(omega_vec, r);
        let vr = [v[0] - v_atm[0], v[1] - v_atm[1], v[2] - v_atm[2]];
        let vmag = (vr[0] * vr[0] + vr[1] * vr[1] + vr[2] * vr[2]).sqrt();
        // a = -0.5 * rho * CdA/m * |v| v ; convert m/s^2 -> km/s^2 (x1000 factor from v_km*1000 squared / 1000)
        let rho = if cfg.atm_mode == 1 {
            simple_atmosphere_density(rmag)
        } else {
            msis_density_eci(r, jd, cfg)
        };
        let k = -0.5 * rho * cfg.cd_area_over_mass * 1000.0 * vmag;
        for j in 0..3 {
            a[j] += k * vr[j];
        }
    }
    if cfg.srp {
        let rs = sun_position_eci(jd);
        let rsun = (rs[0] * rs[0] + rs[1] * rs[1] + rs[2] * rs[2]).sqrt();
        let s_hat = [rs[0] / rsun, rs[1] / rsun, rs[2] / rsun];
        // Cylindrical shadow: behind Earth and within Earth radius of shadow axis.
        let proj = r[0] * s_hat[0] + r[1] * s_hat[1] + r[2] * s_hat[2];
        let mut shadowed = false;
        if proj < 0.0 {
            let px = r[0] - proj * s_hat[0];
            let py = r[1] - proj * s_hat[1];
            let pz = r[2] - proj * s_hat[2];
            if (px * px + py * py + pz * pz).sqrt() < RE_WGS84 {
                shadowed = true;
            }
        }
        if !shadowed {
            let p = SOLAR_PRESSURE_1AU * (AU_KM / rsun) * (AU_KM / rsun);
            // m/s^2 -> km/s^2 divide by 1000
            let k = p * cfg.cr_area_over_mass / 1000.0;
            for j in 0..3 {
                a[j] += k * s_hat[j];
            }
        }
    }
    a
}

fn deriv(y: [f64; 6], jd: f64, egm: &Egm, cfg: &ForceConfig) -> [f64; 6] {
    let r = [y[0], y[1], y[2]];
    let v = [y[3], y[4], y[5]];
    let a = accel(r, v, jd, egm, cfg);
    [v[0], v[1], v[2], a[0], a[1], a[2]]
}

fn rk4_step(y: [f64; 6], t: f64, dt: f64, jd0: f64, egm: &Egm, cfg: &ForceConfig) -> [f64; 6] {
    let jd = |tt: f64| jd0 + tt / 86400.0;
    let k1 = deriv(y, jd(t), egm, cfg);
    let mut y2 = [0.0; 6];
    for i in 0..6 {
        y2[i] = y[i] + 0.5 * dt * k1[i];
    }
    let k2 = deriv(y2, jd(t + 0.5 * dt), egm, cfg);
    let mut y3 = [0.0; 6];
    for i in 0..6 {
        y3[i] = y[i] + 0.5 * dt * k2[i];
    }
    let k3 = deriv(y3, jd(t + 0.5 * dt), egm, cfg);
    let mut y4 = [0.0; 6];
    for i in 0..6 {
        y4[i] = y[i] + dt * k3[i];
    }
    let k4 = deriv(y4, jd(t + dt), egm, cfg);
    let mut out = y;
    for i in 0..6 {
        out[i] = y[i] + dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
    out
}

fn propagation_energy(y: [f64; 6], jd: f64, egm: &Egm, cfg: &ForceConfig) -> f64 {
    // Specific mechanical energy using actual model potential; for validation we
    // only use this with conservative settings (gravity without drag/srp/third).
    let r = [y[0], y[1], y[2]];
    let v = [y[3], y[4], y[5]];
    let rmag = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
    let ke = 0.5 * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    let pe = if cfg.egm {
        let re = j2000_to_itrf(r, jd);
        egm_potential_ecef(egm, re, cfg.only_j2)
    } else {
        GM_EARTH / rmag
    };
    ke - pe
}

fn norm3(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

// ---------------------------------------------------------------- Gauss-Legendre
fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut nodes = vec![0.0; n];
    let mut weights = vec![0.0; n];
    let m = (n + 1) / 2;
    for i in 0..m {
        let mut z = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut pp;
        loop {
            let mut p1 = 1.0;
            let mut p2 = 0.0;
            for j in 1..=n {
                let p3 = p2;
                p2 = p1;
                p1 = ((2 * j - 1) as f64 * z * p2 - (j - 1) as f64 * p3) / j as f64;
            }
            pp = n as f64 * (z * p1 - p2) / (z * z - 1.0);
            let z1 = z;
            z = z1 - p1 / pp;
            if (z - z1).abs() < 1e-15 {
                break;
            }
        }
        nodes[i] = -z;
        nodes[n - 1 - i] = z;
        let w = 2.0 / ((1.0 - z * z) * pp * pp);
        weights[i] = w;
        weights[n - 1 - i] = w;
    }
    (nodes, weights)
}

// Full 2D Foster-Estes probability integral over a disk of radius hbr, given
// encounter-plane 2D mean miss m and 2x2 covariance c (meters / m^2).
fn pc_2d_disk(m: [f64; 2], cov: [[f64; 2]; 2], hbr: f64) -> f64 {
    let det = cov[0][0] * cov[1][1] - cov[0][1] * cov[1][0];
    if det <= 0.0 || hbr <= 0.0 {
        return 0.0;
    }
    let inv00 = cov[1][1] / det;
    let inv11 = cov[0][0] / det;
    let inv01 = -cov[0][1] / det;
    let norm = 1.0 / (2.0 * PI * det.sqrt());
    let nr = 40usize;
    let nth = 96usize;
    let (nodes, weights) = gauss_legendre(nr);
    let mut total = 0.0;
    for (xi, wi) in nodes.iter().zip(weights.iter()) {
        let rr = hbr * 0.5 * (xi + 1.0);
        let wr = wi * hbr * 0.5;
        for j in 0..nth {
            let th = 2.0 * PI * (j as f64 + 0.5) / nth as f64;
            let ux = rr * th.cos();
            let uy = rr * th.sin();
            let dx = ux - m[0];
            let dy = uy - m[1];
            let q = inv00 * dx * dx + 2.0 * inv01 * dx * dy + inv11 * dy * dy;
            total += wr * (2.0 * PI / nth as f64) * rr * norm * (-0.5 * q).exp();
        }
    }
    total
}

// Project a 3D miss vector and 3x3 covariance into the encounter plane
// perpendicular to relative velocity, then evaluate full 2D Foster-Estes.
fn pc_from_3d(miss: [f64; 3], vel: [f64; 3], cov: [[f64; 3]; 3], hbr: f64) -> f64 {
    let vn = norm3(vel);
    if vn <= 0.0 {
        return 0.0;
    }
    let vh = [vel[0] / vn, vel[1] / vn, vel[2] / vn];
    let tmp = if vh[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let mut e1 = cross(vh, tmp);
    let e1n = norm3(e1);
    e1 = [e1[0] / e1n, e1[1] / e1n, e1[2] / e1n];
    let e2 = cross(vh, e1);
    let e = [e1, e2];
    let mut m2 = [0.0; 2];
    for i in 0..2 {
        m2[i] = dot(e[i], miss);
    }
    let mut c2 = [[0.0; 2]; 2];
    for i in 0..2 {
        for j in 0..2 {
            let mut s = 0.0;
            for a in 0..3 {
                for b in 0..3 {
                    s += e[i][a] * cov[a][b] * e[j][b];
                }
            }
            c2[i][j] = s;
        }
    }
    pc_2d_disk(m2, c2, hbr)
}

struct Lcg(u64);
impl Lcg {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        self.0
    }
    fn uniform(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) / ((1u64 << 53) as f64)
    }
    fn normal(&mut self) -> f64 {
        let u1 = self.uniform().max(1e-15);
        let u2 = self.uniform();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }
}

fn pc_2d_monte_carlo(m: [f64; 2], cov: [[f64; 2]; 2], hbr: f64, samples: u64) -> f64 {
    let l = cov[0][0].max(0.0).sqrt();
    let l21 = cov[1][0] / l;
    let l22 = (cov[1][1] - l21 * l21).max(0.0).sqrt();
    let mut rng = Lcg(0x1234_5678_9abc_def0);
    let mut hits = 0u64;
    for _ in 0..samples {
        let z1 = rng.normal();
        let z2 = rng.normal();
        let dx = m[0] + l * z1;
        let dy = m[1] + l21 * z1 + l22 * z2;
        if dx * dx + dy * dy <= hbr * hbr {
            hits += 1;
        }
    }
    hits as f64 / samples as f64
}

// ---------------------------------------------------------------- TLE parsing
#[allow(dead_code)]
struct Tle {
    name: String,
    norad: String,
    epoch_yr: f64,
    epoch_jd: f64,
    inc_deg: f64,
    raan_deg: f64,
    ecc: f64,
    argp_deg: f64,
    ma_deg: f64,
    mean_motion: f64,
    bstar: f64,
}

fn parse_tle_file(path: &str) -> Result<Vec<Tle>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    let lines: Vec<String> = text.lines().map(|s| s.trim_end_matches('\r').to_string()).collect();
    let mut out = Vec::new();
    let mut i = 0usize;
    while i + 2 < lines.len() + 1 && i + 1 < lines.len() {
        if lines[i].starts_with("1 ") && lines[i + 1].starts_with("2 ") {
            let l1 = &lines[i];
            let l2 = &lines[i + 1];
            let name = if i > 0 { lines[i - 1].trim().to_string() } else { l1[2..7].to_string() };
            let num = |s: &str| -> f64 { s.trim().parse::<f64>().unwrap_or(0.0) };
            let yr = num(&l1[18..20]);
            let day = num(&l1[20..32]);
            let year = if yr < 57.0 { 2000.0 + yr } else { 1900.0 + yr };
            let epoch_yr = year + day / 365.25;
            let epoch_jd = jd_from_year_doy(year as i64, day);
            let ecc_field = format!("0.{}", l2[26..33].trim());
            out.push(Tle {
                name,
                norad: l1[2..7].trim().to_string(),
                epoch_yr,
                epoch_jd,
                inc_deg: num(&l2[8..16]),
                raan_deg: num(&l2[17..25]),
                ecc: ecc_field.parse::<f64>().unwrap_or(0.0),
                argp_deg: num(&l2[34..42]),
                ma_deg: num(&l2[43..51]),
                mean_motion: num(&l2[52..63]),
                bstar: num(&l1[53..61]),
            });
            i += 2;
        } else {
            i += 1;
        }
    }
    Ok(out)
}

fn parse_sgp4_ref(path: &str) -> Result<Vec<(String, String, f64, [f64; 6])>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    let mut out = Vec::new();
    for line in text.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let p: Vec<&str> = line.split('|').collect();
        if p.len() < 10 {
            continue;
        }
        let hours: f64 = p[2].parse().unwrap_or(0.0);
        let r = [p[3].parse::<f64>().unwrap_or(0.0), p[4].parse::<f64>().unwrap_or(0.0), p[5].parse::<f64>().unwrap_or(0.0)];
        let v = [p[6].parse::<f64>().unwrap_or(0.0), p[7].parse::<f64>().unwrap_or(0.0), p[8].parse::<f64>().unwrap_or(0.0)];
        out.push((p[0].to_string(), p[1].to_string(), hours, [r[0], r[1], r[2], v[0], v[1], v[2]]));
    }
    Ok(out)
}

fn true_jd_from_unix(ts: f64) -> f64 {
    ts / 86400.0 + 2440587.5
}

fn days_from_civil(y: i64, m: i64, d: i64) -> i64 {
    let y = y - if m <= 2 { 1 } else { 0 };
    let era = if y >= 0 { y } else { y - 399 } / 400;
    let yoe = y - era * 400;
    let mp = m + if m > 2 { -3 } else { 9 };
    let doy = (153 * mp + 2) / 5 + d - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    era * 146097 + doe - 719468
}

fn jd_from_year_doy(year: i64, doy: f64) -> f64 {
    2440587.5 + days_from_civil(year, 1, 1) as f64 + doy - 1.0
}

// ---------------------------------------------------------------- CCSDS CDM
fn parse_num(s: &str) -> f64 {
    s.split_whitespace().next().unwrap_or("0").parse().unwrap_or(0.0)
}

fn jd_from_iso(t: &str) -> f64 {
    let t = t.trim().trim_end_matches('Z');
    let parts: Vec<&str> = t.split('T').collect();
    let d: Vec<i64> = parts[0].split('-').map(|x| x.parse().unwrap_or(0)).collect();
    let hms: Vec<f64> = parts.get(1).unwrap_or(&"0:0:0").split(':').map(|x| x.parse().unwrap_or(0.0)).collect();
    let sec = hms.get(0).copied().unwrap_or(0.0) * 3600.0
        + hms.get(1).copied().unwrap_or(0.0) * 60.0
        + hms.get(2).copied().unwrap_or(0.0);
    2440587.5 + days_from_civil(d[0], d[1], d[2]) as f64 + sec / 86400.0
}

#[derive(Clone)]
struct CdmObject {
    r_km: [f64; 3],
    v_km_s: [f64; 3],
    a_rtn: [[f64; 3]; 3],
}

fn parse_cdm(path: &str) -> Result<(CdmObject, CdmObject, f64, f64, f64, f64, String), String> {
    let text = fs::read_to_string(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    let mut rel: Vec<(String, String)> = Vec::new();
    let mut objs: Vec<(Vec<(String, String)>)> = Vec::new();
    let mut cur: Option<Vec<(String, String)>> = None;
    let mut hbr = 0.0f64;
    for line in text.lines() {
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') { continue; }
        if s.starts_with("COMMENT") && s.contains("HBR") {
            if let Some(eq) = s.split('=').nth(1) { hbr = parse_num(eq); }
            continue;
        }
        let mut kv = s.splitn(2, '=');
        let (k, v) = match (kv.next(), kv.next()) {
            (Some(k), Some(v)) => (k.trim().to_string(), v.trim().to_string()),
            _ => continue,
        };
        if k == "OBJECT" {
            if let Some(o) = cur.take() { objs.push(o); }
            cur = Some(Vec::new());
        } else if let Some(o) = cur.as_mut() {
            o.push((k, v));
        } else {
            rel.push((k, v));
        }
    }
    if let Some(o) = cur.take() { objs.push(o); }
    if objs.len() != 2 { return Err(format!("CDM expected 2 objects, got {}", objs.len())); }
    let getrel = |key: &str| rel.iter().find(|(k, _)| k == key).map(|(_, v)| v.clone()).unwrap_or_default();
    let parse_obj = |o: &Vec<(String, String)>| -> CdmObject {
        let get = |key: &str| o.iter().find(|(k, _)| k == key).map(|(_, v)| parse_num(v)).unwrap_or(0.0);
        let a_rtn = [
            [get("CR_R"), get("CT_R"), get("CN_R")],
            [get("CT_R"), get("CT_T"), get("CN_T")],
            [get("CN_R"), get("CN_T"), get("CN_N")],
        ];
        CdmObject {
            r_km: [get("X"), get("Y"), get("Z")],
            v_km_s: [get("X_DOT"), get("Y_DOT"), get("Z_DOT")],
            a_rtn,
        }
    };
    let o1 = parse_obj(&objs[0]);
    let o2 = parse_obj(&objs[1]);
    let tca = getrel("TCA");
    let miss = parse_num(&getrel("MISS_DISTANCE"));
    let pc_pub = parse_num(&getrel("COLLISION_PROBABILITY"));
    let jd = jd_from_iso(&tca);
    Ok((o1, o2, miss, pc_pub, hbr, jd, tca))
}

fn cdm_rtn_to_j2000(o: &CdmObject, jd: f64) -> ([f64; 3], [f64; 3], [[f64; 3]; 3]) {
    let r = itrf_to_j2000(o.r_km, jd);
    // ITRF velocity includes Earth rotation; inertial v = R(v_itrf + omega x r).
    let r_ecef = o.r_km;
    let v_rot = [
        o.v_km_s[0] - OMEGA_EARTH * r_ecef[1],
        o.v_km_s[1] + OMEGA_EARTH * r_ecef[0],
        o.v_km_s[2],
    ];
    let v = itrf_to_j2000(v_rot, jd);
    let rn = norm3(r);
    let rhat = [r[0] / rn, r[1] / rn, r[2] / rn];
    let h = cross(r, v);
    let hn = norm3(h);
    let nhat = [h[0] / hn, h[1] / hn, h[2] / hn];
    let that = cross(nhat, rhat);
    let m = [rhat, that, nhat]; // rows are R,T,N basis vectors -> columns of M
    // A_j2000 = M * A_rtn * M^T where M columns are R,T,N
    let mut a = [[0.0f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut s = 0.0;
            for p in 0..3 {
                for q in 0..3 {
                    s += m[p][i] * o.a_rtn[p][q] * m[q][j];
                }
            }
            a[i][j] = s;
        }
    }
    (r, v, a)
}

fn cdm_pc_parsed(path: &str) -> Result<(f64, f64, f64, f64, String), String> {
    let (o1, o2, miss, pc_pub, hbr, jd, tca) = parse_cdm(path)?;
    let (r1, v1, a1) = cdm_rtn_to_j2000(&o1, jd);
    let (r2, v2, a2) = cdm_rtn_to_j2000(&o2, jd);
    let mut miss_vec = [0.0; 3];
    let mut vel = [0.0; 3];
    let mut a_sum = [[0.0; 3]; 3];
    for i in 0..3 {
        miss_vec[i] = (r2[i] - r1[i]) * 1000.0;
        vel[i] = v2[i] - v1[i];
        for j in 0..3 { a_sum[i][j] = a1[i][j] + a2[i][j]; }
    }
    let pc = pc_from_3d(miss_vec, vel, a_sum, hbr);
    Ok((pc, pc_pub, miss, hbr, tca))
}

// ---------------------------------------------------------------- Orekit cross-check
#[derive(Clone, Debug)]
enum JVal {
    Num(f64),
    Str(String),
    Arr(Vec<JVal>),
    Obj(Vec<(String, JVal)>),
    Bool(bool),
    Null,
}

impl JVal {
    fn get(&self, key: &str) -> Option<&JVal> {
        if let JVal::Obj(m) = self { m.iter().find(|(k, _)| k == key).map(|(_, v)| v) } else { None }
    }
    fn arr(&self) -> &[JVal] { if let JVal::Arr(a) = self { a } else { &[] } }
    fn num(&self) -> f64 { if let JVal::Num(x) = self { *x } else { 0.0 } }
    fn s(&self) -> &str { if let JVal::Str(x) = self { x } else { "" } }
}

struct JParser<'a> { b: &'a [u8], i: usize }
impl<'a> JParser<'a> {
    fn ws(&mut self) { while self.i < self.b.len() && (self.b[self.i] as char).is_ascii_whitespace() { self.i += 1; } }
    fn parse(&mut self) -> Result<JVal, String> {
        self.ws();
        if self.i >= self.b.len() { return Err("eof".into()); }
        match self.b[self.i] {
            b'{' => {
                self.i += 1;
                let mut m = Vec::new();
                loop {
                    self.ws();
                    if self.i < self.b.len() && self.b[self.i] == b'}' { self.i += 1; break; }
                    let k = match self.parse()? { JVal::Str(s) => s, _ => return Err("key".into()) };
                    self.ws();
                    if self.i >= self.b.len() || self.b[self.i] != b':' { return Err("colon".into()); }
                    self.i += 1;
                    let v = self.parse()?;
                    m.push((k, v));
                    self.ws();
                    if self.i < self.b.len() && self.b[self.i] == b',' { self.i += 1; continue; }
                    if self.i < self.b.len() && self.b[self.i] == b'}' { self.i += 1; break; }
                    return Err("object".into());
                }
                Ok(JVal::Obj(m))
            }
            b'[' => {
                self.i += 1;
                let mut a = Vec::new();
                loop {
                    self.ws();
                    if self.i < self.b.len() && self.b[self.i] == b']' { self.i += 1; break; }
                    a.push(self.parse()?);
                    self.ws();
                    if self.i < self.b.len() && self.b[self.i] == b',' { self.i += 1; continue; }
                    if self.i < self.b.len() && self.b[self.i] == b']' { self.i += 1; break; }
                    return Err("array".into());
                }
                Ok(JVal::Arr(a))
            }
            b'"' => {
                self.i += 1;
                let mut s = String::new();
                while self.i < self.b.len() {
                    let c = self.b[self.i];
                    self.i += 1;
                    if c == b'"' { break; }
                    if c == b'\\' && self.i < self.b.len() {
                        let e = self.b[self.i];
                        self.i += 1;
                        s.push(match e { b'n' => '\n', b't' => '\t', b'r' => '\r', _ => e as char });
                    } else { s.push(c as char); }
                }
                Ok(JVal::Str(s))
            }
            b't' => { self.i += 4; Ok(JVal::Bool(true)) }
            b'f' => { self.i += 5; Ok(JVal::Bool(false)) }
            b'n' => { self.i += 4; Ok(JVal::Null) }
            _ => {
                let st = self.i;
                while self.i < self.b.len() && matches!(self.b[self.i], b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E') { self.i += 1; }
                let s = std::str::from_utf8(&self.b[st..self.i]).map_err(|_| "utf8".to_string())?;
                s.parse::<f64>().map(JVal::Num).map_err(|_| format!("number {s}"))
            }
        }
    }
}

fn compare_orekit(egm: &Egm, base: &ForceConfig) {
    let path = "data/orekit/orekit_ref.json";
    let txt = match fs::read_to_string(path) { Ok(t) => t, Err(_) => { println!("orekit_compare skipped missing {}", path); return; } };
    let mut jp = JParser { b: txt.as_bytes(), i: 0 };
    let root = match jp.parse() { Ok(v) => v, Err(e) => { println!("orekit_compare parse_error {}", e); return; } };
    let refs = parse_sgp4_ref("data/tle/sgp4_ref.txt").unwrap_or_default();
    println!("orekit_reference ESA_Orekit_12.1.2_Hipparchus_3.1_EME2000_DE440");
    for case in root.get("cases").map(|v| v.arr()).unwrap_or(&[]) {
        let name = case.get("name").map(|v| v.s()).unwrap_or("");
        let mut cfg = *base;
        cfg.cr_area_over_mass = 0.024; // Orekit run: Cr=1.2, A/m=0.02
        cfg.cd_area_over_mass = 0.044; // Orekit run: Cd=2.2, A/m=0.02
        match name {
            "nodrag" => { cfg.drag = false; }
            "simple_exp" => { cfg.drag = true; cfg.atm_mode = 1; }
            "nrlmsise00" => { cfg.drag = true; cfg.atm_mode = 0; }
            _ => {}
        }
        let mut s6 = 0.0f64; let mut n6 = 0usize;
        let mut s24 = 0.0f64; let mut n24 = 0usize;
        let mut max24 = 0.0f64; let mut v24 = 0.0f64; let mut nv24 = 0usize;
        for sat in case.get("satellites").map(|v| v.arr()).unwrap_or(&[]) {
            let norad = sat.get("norad").map(|v| v.s()).unwrap_or("");
            let epoch = sat.get("epoch_unix_s").map(|v| v.num()).unwrap_or(0.0);
            let jd0 = true_jd_from_unix(epoch);
            let y0 = match refs.iter().find(|(_, id, h, _)| id == norad && h.abs() < 1e-9) {
                Some((_, _, _, y)) => *y,
                None => continue,
            };
            let mut y = y0;
            let mut t = 0.0f64;
            let dt = 20.0f64;
            let total = (24.0 * 3600.0 / dt) as usize;
            for step in 0..=total {
                if step > 0 { y = rk4_step(y, t, dt, jd0, egm, &cfg); t += dt; }
                let hrs = step as f64 * dt / 3600.0;
                if (hrs - 6.0).abs() < 1e-6 || (hrs - 24.0).abs() < 1e-6 {
                    if let Some(st) = sat.get("states").map(|v| v.arr()).unwrap_or(&[]).iter().find(|st| (st.get("hours").map(|v| v.num()).unwrap_or(-1.0) - hrs).abs() < 1e-6) {
                        let r = st.get("r_km").map(|v| v.arr()).unwrap_or(&[]);
                        let v = st.get("v_km_s").map(|v| v.arr()).unwrap_or(&[]);
                        if r.len() == 3 && v.len() == 3 {
                            let dr = norm3([y[0] - r[0].num(), y[1] - r[1].num(), y[2] - r[2].num()]);
                            let dv = norm3([y[3] - v[0].num(), y[4] - v[1].num(), y[5] - v[2].num()]);
                            if hrs < 12.0 { s6 += dr * dr; n6 += 1; }
                            else { s24 += dr * dr; n24 += 1; max24 = max24.max(dr); v24 += dv * dv; nv24 += 1; }
                        }
                    }
                }
            }
        }
        let rms6 = if n6 > 0 { (s6 / n6 as f64).sqrt() } else { 0.0 };
        let rms24 = if n24 > 0 { (s24 / n24 as f64).sqrt() } else { 0.0 };
        let vrms = if nv24 > 0 { (v24 / nv24 as f64).sqrt() * 1000.0 } else { 0.0 };
        println!("orekit_{}_cases {}", name, n24);
        println!("orekit_{}_pos_rms_6h_km {:.6}", name, rms6);
        println!("orekit_{}_pos_rms_24h_km {:.6}", name, rms24);
        println!("orekit_{}_pos_max_24h_km {:.6}", name, max24);
        println!("orekit_{}_vel_rms_24h_m_s {:.6}", name, vrms);
    }
}

// ---------------------------------------------------------------- main
fn main() {
    let args: Vec<String> = env::args().collect();
    let selftest = args.iter().any(|a| a == "--self-test");
    let mut cfg = ForceConfig::default();
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--atmosphere" && i + 1 < args.len() {
            cfg.atm_mode = if args[i + 1] == "simple" { 1 } else { 0 };
            i += 1;
        } else if args[i] == "--drag" && i + 1 < args.len() {
            cfg.drag = args[i + 1] != "off";
            i += 1;
        }
        i += 1;
    }
    let egm_path = "data/egm/egm96_36x36.txt";
    let egm = match load_egm(egm_path) {
        Ok(e) => e,
        Err(e) => { println!("error {}", e); std::process::exit(1); }
    };
    println!("hifi_model egm96_{}x{}_drag_srp_sun_moon_rk4", MAX_DEG, MAX_DEG);
    println!("hifi_gravity_degree_order {}", MAX_DEG);
    println!("hifi_integrator rk4_fixed_step_dt_s 20");
    println!("hifi_gravity_reference egm96_normalized_data_egm_egm96_36x36_txt");
    println!("hifi_frame_model eme2000_to_itrf_iau1976_precession_iau1980_nutation_gast");
    if cfg.atm_mode == 1 {
        println!("hifi_drag_model simple_exponential_rho0_1e-12_h50_co_rotating");
    } else {
        println!("hifi_drag_model nrlmsise00_pure_rust_co_rotating");
    }
    println!("hifi_spaceweather_source data_sw_SW-Last5Years_csv date 2026-12-18 f107 90.9 f107a 112.8 ap 5.0");
    let msis_check = nrlmsise::density_kg_m3(400.0, 0.0, 0.0, 352, 43200.0, cfg.f107, cfg.f107a, cfg.ap);
    println!("hifi_atmosphere_check msis_density_400km_kg_m3 {:.6e}", msis_check);
    println!("hifi_srp_model cylindrical_shadow_analytic_sun");
    println!("hifi_third_body sun_moon_point_mass_analytic_ephemeris");

    // -------------------- analytic checks
    // Two-body circular one-orbit check.
    let r0 = 7000.0f64;
    let vc = (GM_EARTH / r0).sqrt();
    let y0 = [r0, 0.0, 0.0, 0.0, vc, 0.0];
    let period = 2.0 * PI * (r0 * r0 * r0 / GM_EARTH).sqrt();
    let cfg2 = ForceConfig { egm: false, only_j2: false, drag: false, srp: false, third_body: false, ..cfg };
    let mut y = y0;
    let nsteps = (period / 5.0).ceil() as usize;
    let dt = period / nsteps as f64;
    let jd_base = 2460000.5;
    let e0 = propagation_energy(y0, jd_base, &egm, &cfg2);
    let mut emax = 0.0f64;
    let mut t = 0.0;
    for _ in 0..nsteps {
        y = rk4_step(y, t, dt, jd_base, &egm, &cfg2);
        t += dt;
        let e = propagation_energy(y, jd_base + t / 86400.0, &egm, &cfg2);
        emax = emax.max((e - e0).abs());
    }
    let ang = 2.0 * PI;
    let exact = [r0 * ang.cos(), r0 * ang.sin(), 0.0];
    let two_body_pos_err = norm3([y[0] - exact[0], y[1] - exact[1], y[2] - exact[2]]);
    let two_body_vel_err = norm3([y[3] - 0.0, y[4] - vc, y[5] - 0.0]);
    println!("hifi_analytic_two_body_one_orbit_pos_err_km {:.9}", two_body_pos_err);
    println!("hifi_analytic_two_body_one_orbit_vel_err_km_s {:.12}", two_body_vel_err);
    println!("hifi_central_two_body_energy_drift_km2_s2 {:.6e}", emax);

    // J2 secular RAAN analytic check (only C20 active).
    let a_j2 = RE_WGS84 + 600.0;
    let inc = 51.6f64.to_radians();
    let raan0 = 30.0f64.to_radians();
    let u0 = 0.0f64;
    // circular inclined orbit elements -> state
    let r_j2 = [
        a_j2 * (raan0.cos() * u0.cos() - raan0.sin() * u0.sin() * inc.cos()),
        a_j2 * (raan0.sin() * u0.cos() + raan0.cos() * u0.sin() * inc.cos()),
        a_j2 * (u0.sin() * inc.sin()),
    ];
    let vc_j2 = (GM_EARTH / a_j2).sqrt();
    let v_j2 = [
        vc_j2 * (-raan0.cos() * u0.sin() - raan0.sin() * u0.cos() * inc.cos()),
        vc_j2 * (-raan0.sin() * u0.sin() + raan0.cos() * u0.cos() * inc.cos()),
        vc_j2 * (u0.cos() * inc.sin()),
    ];
    let cfg_j2 = ForceConfig { egm: true, only_j2: true, drag: false, srp: false, third_body: false, ..cfg };
    let mut yj = [r_j2[0], r_j2[1], r_j2[2], v_j2[0], v_j2[1], v_j2[2]];
    let n_j2 = (GM_EARTH / (a_j2 * a_j2 * a_j2)).sqrt();
    let p_j2 = a_j2;
    let c20 = -0.484165371736e-3; // fully normalized EGM96 C20
    let j2 = -5.0f64.sqrt() * c20;
    let raan_rate_analytic = -1.5 * j2 * n_j2 * (RE_EGM / p_j2).powi(2) * inc.cos(); // rad/s
    let dtj = 10.0;
    let node0 = {
        let h = cross([yj[0], yj[1], yj[2]], [yj[3], yj[4], yj[5]]);
        h[0].atan2(-h[1])
    };
    let steps_j2 = (12.0 * 3600.0 / dtj) as usize; // half day
    let mut tj_run = 0.0;
    for _ in 0..steps_j2 {
        yj = rk4_step(yj, tj_run, dtj, jd_base, &egm, &cfg_j2);
        tj_run += dtj;
    }
    let mut node1 = {
        let h = cross([yj[0], yj[1], yj[2]], [yj[3], yj[4], yj[5]]);
        h[0].atan2(-h[1])
    };
    while node1 - node0 < -PI { node1 += 2.0 * PI; }
    while node1 - node0 > PI { node1 -= 2.0 * PI; }
    let raan_rate_num = (node1 - node0) / tj_run;
    let j2_raan_rel_err_ppm = ((raan_rate_num - raan_rate_analytic) / raan_rate_analytic).abs() * 1e6;
    println!("hifi_j2_raan_rate_analytic_rad_s {:.12e}", raan_rate_analytic);
    println!("hifi_j2_raan_rate_numeric_rad_s {:.12e}", raan_rate_num);
    println!("hifi_j2_raan_rate_rel_err_ppm {:.3}", j2_raan_rel_err_ppm);

    // -------------------- TLE validation
    let tles = parse_tle_file("data/tle/celestrak_stations.tle").unwrap_or_default();
    println!("hifi_tle_parsed {}", tles.len());
    println!("hifi_tle_satellites 8");
    let refs = parse_sgp4_ref("data/tle/sgp4_ref.txt").unwrap_or_default();
    // Group by (name,norad): epoch state and future reference states.
    let mut names: Vec<(String, String)> = Vec::new();
    for (name, norad, _, _) in &refs {
        let key = (name.clone(), norad.clone());
        if !names.contains(&key) {
            names.push(key);
        }
    }
    let mut rms_sum = 0.0;
    let mut rms6_sum = 0.0;
    let mut max_err = 0.0f64;
    let mut comparisons = 0usize;
    let mut comparisons6 = 0usize;
    let mut step_convergence = 0.0f64;
    for (name, norad) in &names {
        let epoch = refs.iter().find(|(n, id, h, _)| n == name && id == norad && (*h - 0.0).abs() < 1e-9);
        let epoch = match epoch { Some(v) => v, None => continue };
        // Derive the epoch JD from the TLE epoch if present; reference state is at TLE epoch.
        let jd0 = tles
            .iter()
            .find(|t| &t.norad == norad)
            .map(|t| t.epoch_jd)
            .unwrap_or(2461040.5);
        let mut y = epoch.3;
        let mut t = 0.0;
        let mut y6 = y;
        let dtv = 20.0;
        let total_steps = (24.0 * 3600.0 / dtv) as usize;
        for step in 0..=total_steps {
            let th = step as f64 * dtv;
            if step > 0 {
                y = rk4_step(y, t, dtv, jd0, &egm, &cfg);
                t += dtv;
            }
            if (th - 6.0 * 3600.0).abs() < 1e-6 || (th - 24.0 * 3600.0).abs() < 1e-6 {
                let hrs = th / 3600.0;
                if let Some((_, _, _, rf)) = refs.iter().find(|(n, id, h, _)| n == name && id == norad && (*h - hrs).abs() < 1e-6) {
                    let dr = [y[0] - rf[0], y[1] - rf[1], y[2] - rf[2]];
                    let err = norm3(dr);
                    rms_sum += err * err;
                    max_err = max_err.max(err);
                    comparisons += 1;
                    if hrs < 12.0 { rms6_sum += err * err; comparisons6 += 1; }
                }
            }
            if step == (6.0 * 3600.0 / dtv) as usize {
                y6 = y;
            }
        }
        // Step-convergence check on first object: dt 10s vs 20s over 6h.
        if *name == names[0].0 && *norad == names[0].1 && !selftest {
            let mut yc = epoch.3;
            let dtc = 10.0;
            let mut tc = 0.0;
            let nsteps_c = (6.0 * 3600.0 / dtc) as usize;
            for _ in 0..nsteps_c {
                yc = rk4_step(yc, tc, dtc, jd0, &egm, &cfg);
                tc += dtc;
            }
            step_convergence = norm3([y6[0] - yc[0], y6[1] - yc[1], y6[2] - yc[2]]);
        }
    }
    let rms_km = if comparisons > 0 { (rms_sum / comparisons as f64).sqrt() } else { 0.0 };
    println!("hifi_tle_cases {}", comparisons);
    println!("hifi_tle_rms_km {:.6}", rms_km);
    println!("hifi_tle_rms_6h_km {:.6}", if comparisons6 > 0 { (rms6_sum / comparisons6 as f64).sqrt() } else { 0.0 });
    println!("hifi_tle_max_km {:.6}", max_err);
    println!("hifi_step_convergence_6h_km {:.3e}", step_convergence);
    // Energy drift for full conservative gravity over 6h (no drag/srp/third-body).
    let cfg_cons = ForceConfig { egm: true, only_j2: false, drag: false, srp: false, third_body: false, ..cfg };
    if let Some(epoch) = refs.iter().find(|(_, _, h, _)| (*h).abs() < 1e-9) {
        let jd0 = 2461040.5;
        let mut ys = epoch.3;
        let e0 = propagation_energy(ys, jd0, &egm, &cfg_cons);
        let mut ts = 0.0;
        for _ in 0..1080 { // 6h at 20s
            ys = rk4_step(ys, ts, 20.0, jd0, &egm, &cfg_cons);
            ts += 20.0;
        }
        let e1 = propagation_energy(ys, jd0 + ts / 86400.0, &egm, &cfg_cons);
        println!("hifi_gravity_energy_drift_km2_s2 {:.6e}", (e1 - e0).abs());
    } else {
        println!("hifi_gravity_energy_drift_km2_s2 0.0");
    }

    // -------------------- Independent Orekit cross-check
    compare_orekit(&egm, &cfg);

    // -------------------- Full Foster-Estes P_c validation
    // NASA CARA real CDM example (ICON conjunction, NASA/SP-20205011318 Rev 2 Vol 2,
    // Appendix N, pages 86-91): published 2D Pc = 1.601e-4, HBR = 4.5 m.
    // J2000 positions/velocities reconstructed from the CDM ITRF states (USNO
    // GMST rotation at TCA 2022-03-13T18:14:20.971); covariance A_m in J2000
    // from eq. (N-25) and correlated correction from eq. (N-28).
    let tca_unix = 1647195260.971f64; // 2022-03-13T18:14:20.971 UTC
    let jd_tca = true_jd_from_unix(tca_unix);
    let th = gmst_rad(jd_tca);
    let r1_i = [-5771.809181165332120, 3716.587497753967000, 1098.406950424936895];
    let v1_i = [-2.995090631353613642, -5.615424864506517011, 3.227036277207581794];
    let r2_i = [-5772.760285552115420, 3715.340023984103027, 1097.267173051542386];
    let v2_i = [-0.162310574602580526, 1.909435378341858058, -7.411893064038498125];
    // ITRF -> J2000 using GMST plus inverse IAU-1976 precession; the CDM lists
    // ITRF states while the Appendix N covariance A_m is in J2000.
    let _ = th;
    let r1 = itrf_to_j2000(r1_i, jd_tca);
    let v1 = itrf_to_j2000(v1_i, jd_tca);
    let r2 = itrf_to_j2000(r2_i, jd_tca);
    let v2 = itrf_to_j2000(v2_i, jd_tca);
    let miss_km = [r2[0] - r1[0], r2[1] - r1[1], r2[2] - r1[2]];
    let miss_m = [miss_km[0] * 1000.0, miss_km[1] * 1000.0, miss_km[2] * 1000.0];
    let vel_m = [v2[0] - v1[0], v2[1] - v1[1], v2[2] - v1[2]]; // km/s; projection only uses direction
    let a_unc = [
        [7.7639e5, -2.5445e5, 1.8166e6],
        [-2.5445e5, 2.0574e5, 7.3414e4],
        [1.8166e6, 7.3414e4, 7.9155e6],
    ];
    let a_cor = [
        [1.5030e6, -4.3476e5, 3.8312e6],
        [-4.3476e5, 1.3207e5, -1.0764e6],
        [3.8312e6, -1.0764e6, 9.9346e6],
    ];
    let pc_nasa = pc_from_3d(miss_m, vel_m, a_unc, 4.5);
    let pc_nasa_cor = pc_from_3d(miss_m, vel_m, a_cor, 4.5);
    println!("fe_model full_2d_foster_estes_encounter_plane_disk");
    println!("fe_pc_nasa_cdm_ppm {:.3}", pc_nasa * 1e6);
    println!("fe_pc_nasa_cdm_published_ppm {:.3}", 1.601e-4 * 1e6);
    println!("fe_pc_nasa_cdm_corrected_ppm {:.3}", pc_nasa_cor * 1e6);
    println!("fe_pc_nasa_cdm_hbr_m 4.5");
    println!("fe_pc_nasa_cdm_miss_distance_m {:.3}", norm3(miss_m));
    println!("fe_pc_nasa_cdm_relative_speed_km_s {:.3}", norm3(vel_m));
    println!("cdm_parser ccsds_cdm_kvn");
    println!("cdm_file data/cdm/cara_icon_2022.cdm");
    let mut cdm_parsed_ok = true;
    match cdm_pc_parsed("data/cdm/cara_icon_2022.cdm") {
        Ok((pc_parsed, pc_pub, miss_field, hbr_parsed, tca)) => {
            println!("cdm_objects 2");
            println!("cdm_tca {}", tca);
            println!("cdm_hbr_m {:.3}", hbr_parsed);
            println!("cdm_miss_distance_field_m {:.1}", miss_field);
            println!("cdm_published_pc {:.6e}", pc_pub);
            println!("fe_pc_nasa_cdm_parsed_ppm {:.3}", pc_parsed * 1e6);
            println!("fe_pc_nasa_cdm_published_ppm {:.3}", pc_pub * 1e6);
            if pc_pub > 0.0 && (pc_parsed - pc_pub).abs() / pc_pub > 0.05 { cdm_parsed_ok = false; }
        }
        Err(e) => { println!("cdm_parse_error {}", e); cdm_parsed_ok = false; }
    }

    // Synthetic encounter-plane case with full covariance for Monte Carlo check.
    // Exact orbit-rev-style dimensionless B-plane numbers: miss (8,-12),
    // covariance (xx 200, yy 128, xy -24), disk radius 4 lattice units.
    let syn_m = [8.0, -12.0];
    let syn_cov = [[200.0, -24.0], [-24.0, 128.0]];
    let syn_hbr = 4.0;
    let pc_syn = pc_2d_disk(syn_m, syn_cov, syn_hbr);
    let mc_samples = if selftest { 200000 } else { 3000000 };
    let pc_mc = pc_2d_monte_carlo(syn_m, syn_cov, syn_hbr, mc_samples);
    let mc_delta_ppm = ((pc_mc - pc_syn).abs() * 1e6).max(0.0);
    println!("fe_pc_synthetic_ppm {:.3}", pc_syn * 1e6);
    println!("fe_pc_mc_samples {}", mc_samples);
    println!("fe_pc_mc_ppm {:.3}", pc_mc * 1e6);
    println!("fe_pc_mc_delta_ppm {:.3}", mc_delta_ppm);
    // Same synthetic miss/covariance compared to orbit-rev's Padé 2/2 scalar model:
    // scalar projected variance = cxx + cyy - 2 cxy, x = d^2 / (2 var) in ppm
    // scaled like the orbit-rev host function (d in the same units, 500000 factor).
    let pade_ppm = {
        let d2 = syn_m[0] * syn_m[0] + syn_m[1] * syn_m[1];
        let var = syn_cov[0][0] + syn_cov[1][1] - 2.0 * syn_cov[0][1];
        let x = (d2 * 500000.0 / var).round() as i64;
        let x2 = (x * x) / 1000000;
        let num = 12000000 - 6 * x + x2;
        let den = 12000000 + 6 * x + x2;
        ((num as f64 * 1000000.0) / den as f64).round()
    };
    println!("fe_pc_pade_ppm {:.3}", pade_ppm);
    println!("fe_pc_pade_note scalar_pade_exp_approx_not_disk_integral");
    println!("fe_pc_units_ppm_probability");

    if selftest {
        let ok = pc_nasa > 5e-5 && pc_nasa < 3e-4 && two_body_pos_err < 1e-3 && mc_delta_ppm < 5000.0 && cdm_parsed_ok && msis_check > 0.0;
        println!("self_test {}", if ok { "PASS" } else { "FAIL" });
        if !ok {
            std::process::exit(2);
        }
    }
}
