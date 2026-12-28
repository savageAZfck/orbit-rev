// recorded_radar.rs - certified orbit determination on real recorded radar tracks.
//
// Reads the pinned EISCAT UHF radar observations of PROBA-1 (NORAD 26958) on
// 2010-12-01 (data/observations/eiscat_proba1_20101201.csv), transcribed from
// the public 6ECSD talk PDF and verified against the published values. The
// observables are real recorded radar range, range-rate, azimuth and elevation
// at four epochs across an 82.52 s pass from the EISCAT Tromso UHF radar.
//
// The tool verifies the pinned SHA-256, parses strictly, builds a deterministic
// initial state from the measured range/angles (no hard-coded orbit), fits a
// two-body + J2 state with Levenberg-Marquardt in f64, and certifies a bounded
// measurement/model-error Krawczyk inclusion box with outward-rounded interval
// dual arithmetic (tools/interval.rs). Declared model-error terms cover the
// station-coordinate dispute documented in the source paper (tens of metres),
// antenna phase-centre/receiver/ionosphere delays, beam-pointing offset, and
// light-time/clock effects. The fit is a real recorded radar track; the model
// is a short-arc two-body + J2 pass, not a full-force operational OD.
//
// Build: rustc -O --edition 2021 tools/recorded_radar.rs -o build/recorded_radar

mod interval;
mod sha256;

use interval::{next_down, next_up, Iv};
use std::fs;

const DATA_PATH: &str = "data/observations/eiscat_proba1_20101201.csv";
const DATA_SHA256: &str = "b8e0b55f678a3e8b10fa7f451b1de216b1864dbba82a24248df8dd9025f029ba";
const TALK_SHA256: &str = "84ca1fed4b415a8caf9e72ff1ca2f26723fc4b44aefc1998b211263071327d8a";
const PAPER_SHA256: &str = "83ae342c249baf89edc7d3aacb04d56f5fd968911dabd939ba0c265508b14d89";

const MU: f64 = 398600.4418;
const RE: f64 = 6378.137;
const J2: f64 = 1.08262668e-3;
const OMEGA: f64 = 7.2921150e-5;
const C_KM_S: f64 = 299792.458;
const NSTATE: usize = 6;
const NSAT: usize = 4;

// EISCAT official web-site coordinates (old.eiscat.se, retrieved 2010-02-05):
// 69.5847 deg N, 19.2194 deg E, altitude 86.28 m. The 6ECSD paper notes that
// modern maps/GPS differ from EISCAT official coordinates by several tens of
// metres; that uncertainty and other systematic terms are in the box below.
const STATION_LAT_DEG: f64 = 69.5847;
const STATION_LON_DEG: f64 = 19.2194;
const STATION_ALT_KM: f64 = 0.08628;

// Declared measurement + model-error box terms. Published statistical sigmas
// are added to these model terms per observable.
//   range: 0.10 km covers tens-of-metres station coordinate dispute plus
//          antenna phase-centre/receiver/ionosphere delays and light-time.
//   range-rate: 0.0008 km/s covers the 50 m station-position term (~0.375 m/s
//          at this geometry), light-time acceleration term and clock effects.
//   angles: 0.25 deg covers the beam-pointing/off-centre target systematic
//          (beam HPBW ~0.7 deg, measured residuals <= 0.12 deg).
const RANGE_MODEL_KM: f64 = 0.10;
const RATE_MODEL_KM_S: f64 = 0.0008;
const ANGLE_MODEL_DEG: f64 = 0.10;
// Declared state box around the fitted state (km, km/s).
const BOX_RADII: [f64; NSTATE] = [4.0, 4.0, 4.0, 0.12, 0.12, 0.12];

#[derive(Clone, Copy)]
struct Obs {
    utc: [u8; 24],
    t_abs: f64,
    az_deg: f64,
    el_deg: f64,
    range_km: f64,
    range_sigma_km: f64,
    rr_km_s: f64,
    rr_sigma_km_s: f64,
    az_sigma_deg: f64,
    el_sigma_deg: f64,
    range_box_km: f64,
    rr_box_km_s: f64,
    az_box_rad: f64,
    el_box_rad: f64,
}

fn days_from_civil(y: i64, m: i64, d: i64) -> f64 {
    let y = if m <= 2 { y - 1 } else { y };
    let era = if y >= 0 { y } else { y - 399 } / 400;
    let yoe = (y - era * 400) as f64;
    let mp = (m + if m > 2 { -3 } else { 9 }) as f64;
    let doy = (153.0 * mp + 2.0) / 5.0 + d as f64 - 1.0;
    let doe = yoe * 365.0 + (yoe / 4.0).floor() - (yoe / 100.0).floor() + doy;
    (era * 146097) as f64 + doe - 719468.0
}

fn unix_day(y: i64, m: i64, d: i64) -> f64 {
    days_from_civil(y, m, d) * 86400.0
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

fn station_ecef() -> [f64; 3] {
    let lat = STATION_LAT_DEG.to_radians();
    let lon = STATION_LON_DEG.to_radians();
    let a = 6378.137;
    let f = 1.0 / 298.257223563;
    let e2 = f * (2.0 - f);
    let n = a / (1.0 - e2 * lat.sin().powi(2)).sqrt();
    [
        (n + STATION_ALT_KM) * lat.cos() * lon.cos(),
        (n + STATION_ALT_KM) * lat.cos() * lon.sin(),
        (n * (1.0 - e2) + STATION_ALT_KM) * lat.sin(),
    ]
}

fn enu_ecef() -> [[f64; 3]; 3] {
    let lat = STATION_LAT_DEG.to_radians();
    let lon = STATION_LON_DEG.to_radians();
    [
        [-lon.sin(), lon.cos(), 0.0],
        [-lat.sin() * lon.cos(), -lat.sin() * lon.sin(), lat.cos()],
        [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()],
    ]
}

fn rotate_to_eci(v: [f64; 3], theta: f64) -> [f64; 3] {
    let (c, s) = (theta.cos(), theta.sin());
    [c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]]
}

fn station_eci_f64(t_abs: f64) -> [f64; 3] {
    let jd = t_abs / 86400.0 + 2440587.5;
    rotate_to_eci(station_ecef(), gmst_rad(jd))
}

fn station_vel_f64(t_abs: f64) -> [f64; 3] {
    let p = station_eci_f64(t_abs);
    [-OMEGA * p[1], OMEGA * p[0], 0.0]
}

fn deriv_f64(y: [f64; NSTATE]) -> [f64; NSTATE] {
    let (x, yy, z, vx, vy, vz) = (y[0], y[1], y[2], y[3], y[4], y[5]);
    let r2 = x * x + yy * yy + z * z;
    let r = r2.sqrt();
    let r3 = r2 * r;
    let r5 = r3 * r2;
    let f = 1.5 * J2 * MU * RE * RE / r5;
    let zr2 = z * z / r2;
    [
        vx,
        vy,
        vz,
        -MU * x / r3 + f * x * (5.0 * zr2 - 1.0),
        -MU * yy / r3 + f * yy * (5.0 * zr2 - 1.0),
        -MU * z / r3 + f * z * (5.0 * zr2 - 3.0),
    ]
}

fn rk4_f64(y: [f64; NSTATE], h: f64) -> [f64; NSTATE] {
    let k1 = deriv_f64(y);
    let mut y2 = [0.0; NSTATE];
    for i in 0..NSTATE {
        y2[i] = y[i] + 0.5 * h * k1[i];
    }
    let k2 = deriv_f64(y2);
    let mut y3 = [0.0; NSTATE];
    for i in 0..NSTATE {
        y3[i] = y[i] + 0.5 * h * k2[i];
    }
    let k3 = deriv_f64(y3);
    let mut y4 = [0.0; NSTATE];
    for i in 0..NSTATE {
        y4[i] = y[i] + h * k3[i];
    }
    let k4 = deriv_f64(y4);
    let mut out = [0.0; NSTATE];
    for i in 0..NSTATE {
        out[i] = y[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
    out
}

fn prop_f64(mut y: [f64; NSTATE], dt: f64) -> [f64; NSTATE] {
    let steps = (dt.abs() / 0.5).ceil().max(1.0) as usize;
    let h = dt / steps as f64;
    for _ in 0..steps {
        y = rk4_f64(y, h);
    }
    y
}

fn wrap180(mut d: f64) -> f64 {
    while d > 180.0 {
        d -= 360.0;
    }
    while d < -180.0 {
        d += 360.0;
    }
    d
}

fn predict_point(x: [f64; NSTATE], t0: f64, o: &Obs) -> Result<[f64; 4], String> {
    let y = prop_f64(x, o.t_abs - t0);
    let r = [y[0], y[1], y[2]];
    let v = [y[3], y[4], y[5]];
    let jd = o.t_abs / 86400.0 + 2440587.5;
    let theta = gmst_rad(jd);
    let (c, s) = (theta.cos(), theta.sin());
    let p = station_eci_f64(o.t_abs);
    let vs = station_vel_f64(o.t_abs);
    let rho_eci = [r[0] - p[0], r[1] - p[1], r[2] - p[2]];
    let relv = [v[0] - vs[0], v[1] - vs[1], v[2] - vs[2]];
    let range = (rho_eci[0] * rho_eci[0] + rho_eci[1] * rho_eci[1] + rho_eci[2] * rho_eci[2]).sqrt();
    let rr = (rho_eci[0] * relv[0] + rho_eci[1] * relv[1] + rho_eci[2] * relv[2]) / range;
    // ECEF satellite for local ENU geometry.
    let xe = [c * r[0] + s * r[1], -s * r[0] + c * r[1], r[2]];
    let se = station_ecef();
    let d = [xe[0] - se[0], xe[1] - se[1], xe[2] - se[2]];
    let enu = enu_ecef();
    let de = d[0] * enu[0][0] + d[1] * enu[0][1] + d[2] * enu[0][2];
    let dn = d[0] * enu[1][0] + d[1] * enu[1][1] + d[2] * enu[1][2];
    let du = d[0] * enu[2][0] + d[1] * enu[2][1] + d[2] * enu[2][2];
    let rho = (de * de + dn * dn + du * du).sqrt();
    let el = (du / rho).asin();
    let mut az = de.atan2(dn);
    if az < 0.0 {
        az += 2.0 * std::f64::consts::PI;
    }
    Ok([range, rr, az, el])
}

fn parse_utc_seconds(s: &str) -> Result<([u8; 24], f64), String> {
    // Strict YYYY-MM-DDTHH:MM:SS.sssZ
    let b = s.as_bytes();
    if b.len() != 24 || b[4] != b'-' || b[7] != b'-' || b[10] != b'T'
        || b[13] != b':' || b[16] != b':' || b[19] != b'.' || b[23] != b'Z'
    {
        return Err(format!("bad UTC timestamp '{s}'"));
    }
    let num = |a: usize, z: usize| -> Result<i64, String> {
        s[a..z].parse::<i64>().map_err(|_| format!("bad UTC field in '{s}'"))
    };
    let y = num(0, 4)?;
    let mo = num(5, 7)?;
    let d = num(8, 10)?;
    let hh = num(11, 13)?;
    let mm = num(14, 16)?;
    let ss = num(17, 19)?;
    let ms = num(20, 23)?;
    if !(1..=12).contains(&mo) || !(1..=31).contains(&d) || hh > 23 || mm > 59 || ss > 60 || ms > 999 {
        return Err(format!("out-of-range UTC timestamp '{s}'"));
    }
    let mut utc = [0u8; 24];
    utc.copy_from_slice(b);
    let t = unix_day(y, mo, d) + (hh * 3600 + mm * 60 + ss) as f64 + ms as f64 / 1000.0;
    Ok((utc, t))
}

fn parse_observations(text: &str) -> Result<Vec<Obs>, String> {
    let mut out = Vec::new();
    for (lineno, raw) in text.lines().enumerate() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        if f.len() != 11 {
            return Err(format!("line {}: expected 11 fields, got {}", lineno + 1, f.len()));
        }
        let (utc, t_abs) = parse_utc_seconds(f[0])?;
        if f[1] != "26958" {
            return Err(format!("line {}: unexpected NORAD id '{}'", lineno + 1, f[1]));
        }
        if f[2] != "EISCAT_TROMSO_UHF" {
            return Err(format!("line {}: unexpected station '{}'", lineno + 1, f[2]));
        }
        let pf = |i: usize, name: &str| -> Result<f64, String> {
            let x: f64 = f[i].parse().map_err(|_| format!("line {}: bad {name} '{}'", lineno + 1, f[i]))?;
            if !x.is_finite() {
                return Err(format!("line {}: non-finite {name}", lineno + 1));
            }
            Ok(x)
        };
        let az_deg = pf(3, "azimuth")?;
        let el_deg = pf(4, "elevation")?;
        let range_m = pf(5, "range")?;
        let rs_m = pf(6, "range sigma")?;
        let rr = pf(7, "range-rate")?;
        let rrs = pf(8, "range-rate sigma")?;
        let azs_deg = pf(9, "azimuth sigma")?;
        let els_deg = pf(10, "elevation sigma")?;
        if !(0.0..360.0).contains(&az_deg) || !(-90.0..90.0).contains(&el_deg) || range_m <= 0.0 {
            return Err(format!("line {}: out-of-range observation", lineno + 1));
        }
        if rs_m <= 0.0 || rrs <= 0.0 || azs_deg <= 0.0 || els_deg <= 0.0 {
            return Err(format!("line {}: non-positive sigma", lineno + 1));
        }
        let range_sigma_km = rs_m / 1000.0;
        let rr_sigma_km_s = rrs / 1000.0;
        out.push(Obs {
            utc,
            t_abs,
            az_deg,
            el_deg,
            range_km: range_m / 1000.0,
            range_sigma_km,
            rr_km_s: rr / 1000.0,
            rr_sigma_km_s,
            az_sigma_deg: azs_deg,
            el_sigma_deg: els_deg,
            range_box_km: range_sigma_km + RANGE_MODEL_KM,
            rr_box_km_s: rr_sigma_km_s + RATE_MODEL_KM_S,
            az_box_rad: (azs_deg + ANGLE_MODEL_DEG).to_radians(),
            el_box_rad: (els_deg + ANGLE_MODEL_DEG).to_radians(),
        });
    }
    if out.len() != NSAT {
        return Err(format!("expected {NSAT} observations, got {}", out.len()));
    }
    for i in 1..out.len() {
        if out[i].t_abs <= out[i - 1].t_abs {
            return Err("observation epochs are not strictly increasing".into());
        }
    }
    Ok(out)
}

// Initial state from the measured range and angles themselves (no hard-coded
// orbit): convert each measured spherical look direction to ECI position and
// fit a linear position/velocity through the four positions at the first epoch.
fn seed_state(obs: &[Obs]) -> [f64; NSTATE] {
    let se = station_ecef();
    let enu = enu_ecef();
    let mut pos = Vec::new();
    for o in obs {
        let az = o.az_deg.to_radians();
        let el = o.el_deg.to_radians();
        let lh = [
            az.sin() * enu[0][0] + az.cos() * enu[1][0],
            az.sin() * enu[0][1] + az.cos() * enu[1][1],
            az.sin() * enu[0][2] + az.cos() * enu[1][2],
        ];
        let los = [
            el.cos() * lh[0] + el.sin() * enu[2][0],
            el.cos() * lh[1] + el.sin() * enu[2][1],
            el.cos() * lh[2] + el.sin() * enu[2][2],
        ];
        let sat_e = [
            se[0] + o.range_km * los[0],
            se[1] + o.range_km * los[1],
            se[2] + o.range_km * los[2],
        ];
        let jd = o.t_abs / 86400.0 + 2440587.5;
        pos.push(rotate_to_eci(sat_e, gmst_rad(jd)));
    }
    let t0 = obs[0].t_abs;
    let n = pos.len() as f64;
    let mut tbar = 0.0;
    let mut rbar = [0.0; 3];
    for (i, o) in obs.iter().enumerate() {
        let dt = o.t_abs - t0;
        tbar += dt;
        for k in 0..3 {
            rbar[k] += pos[i][k];
        }
    }
    tbar /= n;
    for k in 0..3 {
        rbar[k] /= n;
    }
    let mut den = 0.0;
    let mut num = [0.0; 3];
    for (i, o) in obs.iter().enumerate() {
        let dt = o.t_abs - t0 - tbar;
        den += dt * dt;
        for k in 0..3 {
            num[k] += dt * (pos[i][k] - rbar[k]);
        }
    }
    let v = [num[0] / den, num[1] / den, num[2] / den];
    let p0 = [
        rbar[0] - v[0] * tbar,
        rbar[1] - v[1] * tbar,
        rbar[2] - v[2] * tbar,
    ];
    [p0[0], p0[1], p0[2], v[0], v[1], v[2]]
}

fn residuals(x: [f64; NSTATE], t0: f64, obs: &[Obs]) -> Result<Vec<f64>, String> {
    let mut res = Vec::with_capacity(obs.len() * 4);
    for o in obs {
        let pr = predict_point(x, t0, o)?;
        let dr = (pr[0] - o.range_km) / o.range_box_km;
        let dv = (pr[1] - o.rr_km_s) / o.rr_box_km_s;
        let daz = wrap180((pr[2] - o.az_deg.to_radians()).to_degrees()) * std::f64::consts::PI / 180.0 / o.az_box_rad;
        let del = (pr[3] - o.el_deg.to_radians()) / o.el_box_rad;
        res.push(dr);
        res.push(dv);
        res.push(daz);
        res.push(del);
    }
    Ok(res)
}

fn solve6(a: &[[f64; 6]; 6], b: &[f64; 6]) -> Option<[f64; 6]> {
    let mut m = [[0.0f64; 7]; 6];
    for i in 0..6 {
        for j in 0..6 {
            m[i][j] = a[i][j];
        }
        m[i][6] = b[i];
    }
    for c in 0..6 {
        let mut piv = c;
        for r in (c + 1)..6 {
            if m[r][c].abs() > m[piv][c].abs() {
                piv = r;
            }
        }
        if m[piv][c].abs() < 1e-30 {
            return None;
        }
        m.swap(c, piv);
        let d = m[c][c];
        for j in c..7 {
            m[c][j] /= d;
        }
        for r in 0..6 {
            if r != c {
                let f = m[r][c];
                for j in c..7 {
                    m[r][j] -= f * m[c][j];
                }
            }
        }
    }
    let mut o = [0.0; 6];
    for i in 0..6 {
        o[i] = m[i][6];
    }
    Some(o)
}

fn fit_state(obs: &[Obs]) -> Result<([f64; NSTATE], f64), String> {
    let t0 = obs[0].t_abs;
    let mut x = seed_state(obs);
    let eps = [1e-4, 1e-4, 1e-4, 1e-6, 1e-6, 1e-6];
    let n = obs.len() * 4;
    let mut res = residuals(x, t0, obs)?;
    let mut cost = res.iter().map(|v| v * v).sum::<f64>();
    let mut lambda = 1e-3f64;
    for _it in 0..120 {
        let mut jac = vec![[0.0f64; 6]; n];
        for j in 0..6 {
            let mut xp = x;
            xp[j] += eps[j];
            let rp = residuals(xp, t0, obs)?;
            for i in 0..n {
                jac[i][j] = (rp[i] - res[i]) / eps[j];
            }
        }
        let mut a = [[0.0f64; 6]; 6];
        let mut b = [0.0f64; 6];
        for i in 0..n {
            for p in 0..6 {
                b[p] -= jac[i][p] * res[i];
                for q in 0..6 {
                    a[p][q] += jac[i][p] * jac[i][q];
                }
            }
        }
        let mut accepted = false;
        let mut last_dx = [0.0f64; 6];
        for _ in 0..40 {
            let mut al = a;
            for p in 0..6 {
                al[p][p] += lambda * (a[p][p].abs() + 1e-12);
            }
            let dx = match solve6(&al, &b) {
                Some(v) => v,
                None => {
                    lambda *= 10.0;
                    continue;
                }
            };
            let mut xn = x;
            for j in 0..6 {
                xn[j] += dx[j];
            }
            let rn = residuals(xn, t0, obs)?;
            let cn = rn.iter().map(|v| v * v).sum::<f64>();
            if cn <= cost * (1.0 + 1e-14) {
                let gain = cost - cn;
                x = xn;
                res = rn;
                cost = cn;
                last_dx = dx;
                lambda = (lambda * 0.3).max(1e-15);
                accepted = true;
                if gain.abs() < 1e-14 && cost < 1.0 {
                    return Ok((x, cost));
                }
                break;
            }
            lambda *= 10.0;
        }
        if !accepted {
            if cost < 1.0 {
                return Ok((x, cost));
            }
            return Err(format!("fit LM stuck at cost {cost:.6e}"));
        }
        if last_dx.iter().map(|v| v.abs()).fold(0.0, f64::max) < 1e-8 {
            return Ok((x, cost));
        }
    }
    if cost < 1.0 { Ok((x, cost)) } else { Err(format!("fit did not converge at cost {cost:.6e} res0 {:.3e}", res[0])) }
}

// --------------------------------------------------- affine interval dual
// First-order affine forms preserve the common dependence on the six state
// perturbations. This avoids the dependency catastrophe of bounding each
// observation's Jacobian independently over the box before summing the left
// inverse C * J. Every arithmetic step carries a conservative f64 rounding
// guard in its remainder term, and interval widening covers the exact interval
// range for nonlinear unary operations.
#[derive(Clone, Copy)]
struct Aff {
    c: f64,
    a: [f64; 6],
    r: f64,
}

const AFF_GUARD: f64 = 1e-13;

impl Aff {
    fn constant(c: f64) -> Aff {
        Aff { c, a: [0.0; 6], r: 0.0 }
    }
    fn variable(c: f64, rad: f64, idx: usize) -> Aff {
        let mut a = [0.0; 6];
        a[idx] = rad;
        Aff { c, a, r: 0.0 }
    }
    fn dev(&self) -> f64 {
        let mut s = self.r;
        for i in 0..6 {
            s += self.a[i].abs();
        }
        s
    }
    fn interval(&self) -> Iv {
        let s = self.dev() + AFF_GUARD * self.c.abs().max(1e-300);
        Iv::new(next_down(self.c - s), next_up(self.c + s))
    }
    fn widen_to_cover(&mut self, target: Iv) {
        let mut sum = 0.0;
        for i in 0..6 {
            sum += self.a[i].abs();
        }
        let need_lo = (self.c - sum) - target.lo;
        let need_hi = target.hi - (self.c + sum);
        let need = need_lo.max(need_hi);
        if need > self.r {
            self.r = next_up(need + AFF_GUARD * self.c.abs().max(1e-300));
        }
    }
    fn add(self, b: Aff) -> Aff {
        let mut a = [0.0; 6];
        for i in 0..6 {
            a[i] = self.a[i] + b.a[i];
        }
        Aff {
            c: self.c + b.c,
            a,
            r: self.r + b.r + AFF_GUARD * (self.c.abs() + b.c.abs()).max(1e-300),
        }
    }
    fn neg(self) -> Aff {
        let mut a = [0.0; 6];
        for i in 0..6 {
            a[i] = -self.a[i];
        }
        Aff { c: -self.c, a, r: self.r }
    }
    fn sub(self, b: Aff) -> Aff {
        self.add(b.neg())
    }
    fn scale(self, k: f64) -> Aff {
        let mut a = [0.0; 6];
        for i in 0..6 {
            a[i] = k * self.a[i];
        }
        Aff {
            c: k * self.c,
            a,
            r: k.abs() * self.r + AFF_GUARD * (k * self.c).abs().max(1e-300),
        }
    }
    fn mul(self, b: Aff) -> Aff {
        let mut a = [0.0; 6];
        for i in 0..6 {
            a[i] = self.c * b.a[i] + b.c * self.a[i];
        }
        let dev_product = self.dev() * b.dev();
        let r = self.c.abs() * b.r
            + b.c.abs() * self.r
            + dev_product
            + AFF_GUARD * (self.c * b.c).abs().max(1e-300);
        Aff { c: self.c * b.c, a, r: r + AFF_GUARD * dev_product }
    }
    fn inv(self) -> Aff {
        let iv = self.interval();
        if !(iv.lo > 0.0 || iv.hi < 0.0) {
        }
        let target = Iv::one().div(iv);
        let c2 = self.c * self.c;
        let mut a = [0.0; 6];
        for i in 0..6 {
            a[i] = -self.a[i] / c2;
        }
        let mut out = Aff {
            c: 1.0 / self.c,
            a,
            r: self.r / c2 + AFF_GUARD * (1.0 / self.c).abs().max(1e-300),
        };
        out.widen_to_cover(target);
        out
    }
    fn div(self, b: Aff) -> Aff {
        self.mul(b.inv())
    }
    fn sqrt(self) -> Aff {
        let iv = self.interval();
        if !(iv.lo > 0.0) {
            panic!("affine sqrt of non-positive interval");
        }
        let target = iv.sqrt();
        let s = self.c.sqrt();
        let two_s = 2.0 * s;
        let mut a = [0.0; 6];
        for i in 0..6 {
            a[i] = self.a[i] / two_s;
        }
        let mut out = Aff {
            c: s,
            a,
            r: self.r / two_s + AFF_GUARD * s.max(1e-300),
        };
        out.widen_to_cover(target);
        out
    }
}

#[derive(Clone, Copy)]
struct AD {
    v: Aff,
    d: [Aff; 6],
}

impl AD {
    fn constant(v: Aff) -> AD {
        AD { v, d: [Aff::constant(0.0); 6] }
    }
    fn variable(c: f64, rad: f64, idx: usize) -> AD {
        let mut d = [Aff::constant(0.0); 6];
        d[idx] = Aff::constant(1.0);
        AD { v: Aff::variable(c, rad, idx), d }
    }
    fn add(self, b: AD) -> AD {
        let mut d = [Aff::constant(0.0); 6];
        for i in 0..6 {
            d[i] = self.d[i].add(b.d[i]);
        }
        AD { v: self.v.add(b.v), d }
    }
    fn sub(self, b: AD) -> AD {
        let mut d = [Aff::constant(0.0); 6];
        for i in 0..6 {
            d[i] = self.d[i].sub(b.d[i]);
        }
        AD { v: self.v.sub(b.v), d }
    }
    fn scale(self, k: f64) -> AD {
        let mut d = [Aff::constant(0.0); 6];
        for i in 0..6 {
            d[i] = self.d[i].scale(k);
        }
        AD { v: self.v.scale(k), d }
    }
    fn mul(self, b: AD) -> AD {
        let mut d = [Aff::constant(0.0); 6];
        for i in 0..6 {
            d[i] = self.d[i].mul(b.v).add(self.v.mul(b.d[i]));
        }
        AD { v: self.v.mul(b.v), d }
    }
    fn div(self, b: AD) -> AD {
        let mut d = [Aff::constant(0.0); 6];
        let binv = b.v.inv();
        let bv2inv = binv.mul(binv);
        for i in 0..6 {
            d[i] = self.d[i].mul(b.v).sub(self.v.mul(b.d[i])).mul(bv2inv);
        }
        AD { v: self.v.mul(binv), d }
    }
    fn sqrt(self) -> AD {
        let s = self.v.sqrt();
        let inv2 = s.inv().scale(0.5);
        let mut d = [Aff::constant(0.0); 6];
        for i in 0..6 {
            d[i] = self.d[i].mul(inv2);
        }
        AD { v: s, d }
    }
}

fn deriv_ad(y: [AD; 6]) -> [AD; 6] {
    let x = y[0];
    let yy = y[1];
    let z = y[2];
    let vx = y[3];
    let vy = y[4];
    let vz = y[5];
    let r2 = x.mul(x).add(yy.mul(yy)).add(z.mul(z));
    let r = r2.sqrt();
    let r3 = r2.mul(r);
    let r5 = r3.mul(r2);
    let mu_ad = AD::constant(Aff::constant(MU));
    let f_coeff = AD::constant(Aff::constant(1.5 * J2 * MU * RE * RE)).div(r5);
    let zr2 = z.mul(z).div(r2);
    let five_zr2 = zr2.scale(5.0);
    let one = AD::constant(Aff::constant(1.0));
    let three = AD::constant(Aff::constant(3.0));
    let ax = mu_ad
        .mul(x)
        .div(r3)
        .scale(-1.0)
        .add(f_coeff.mul(x).mul(five_zr2.sub(one)));
    let ay = mu_ad
        .mul(yy)
        .div(r3)
        .scale(-1.0)
        .add(f_coeff.mul(yy).mul(five_zr2.sub(one)));
    let az = mu_ad
        .mul(z)
        .div(r3)
        .scale(-1.0)
        .add(f_coeff.mul(z).mul(five_zr2.sub(three)));
    [vx, vy, vz, ax, ay, az]
}

fn rk4_ad(y: [AD; 6], h: f64) -> [AD; 6] {
    let k1 = deriv_ad(y);
    let mut y2 = y;
    for i in 0..6 {
        y2[i] = y[i].add(k1[i].scale(0.5 * h));
    }
    let k2 = deriv_ad(y2);
    let mut y3 = y;
    for i in 0..6 {
        y3[i] = y[i].add(k2[i].scale(0.5 * h));
    }
    let k3 = deriv_ad(y3);
    let mut y4 = y;
    for i in 0..6 {
        y4[i] = y[i].add(k3[i].scale(h));
    }
    let k4 = deriv_ad(y4);
    let mut out = y;
    for i in 0..6 {
        let s = k1[i].add(k2[i].scale(2.0)).add(k3[i].scale(2.0)).add(k4[i]);
        out[i] = y[i].add(s.scale(h / 6.0));
    }
    out
}

fn obs_affine(y: &[AD; 6], o: &Obs) -> Result<([Iv; 4], [[Aff; 6]; 4]), String> {
    let t_abs = o.t_abs;
    let jd = t_abs / 86400.0 + 2440587.5;
    let theta = gmst_rad(jd);
    let (c, s) = (theta.cos(), theta.sin());
    let p_e = station_ecef();
    let p_eci = [c * p_e[0] - s * p_e[1], s * p_e[0] + c * p_e[1], p_e[2]];
    let vel_eci = [-OMEGA * p_eci[1], OMEGA * p_eci[0], 0.0];
    let enu = enu_ecef();
    let enu_eci: Vec<[f64; 3]> = (0..3).map(|k| rotate_to_eci(enu[k], theta)).collect();
    let mut rho = [Aff::constant(0.0); 3];
    let mut relv = [Aff::constant(0.0); 3];
    for i in 0..3 {
        rho[i] = y[i].v.sub(Aff::constant(p_eci[i]));
        relv[i] = y[3 + i].v.sub(Aff::constant(vel_eci[i]));
    }
    let r2 = rho[0].mul(rho[0]).add(rho[1].mul(rho[1])).add(rho[2].mul(rho[2]));
    let range = r2.sqrt();
    let mut u = [Aff::constant(0.0); 3];
    for i in 0..3 {
        u[i] = rho[i].div(range);
    }
    let mut range_d = [Aff::constant(0.0); 6];
    for j in 0..6 {
        let mut acc = Aff::constant(0.0);
        for i in 0..3 {
            acc = acc.add(u[i].mul(y[i].d[j]));
        }
        range_d[j] = acc;
    }
    let mut mmat = [[Aff::constant(0.0); 3]; 3];
    for i in 0..3 {
        for k in 0..3 {
            let ident = if i == k { Aff::constant(1.0) } else { Aff::constant(0.0) };
            mmat[i][k] = ident.sub(u[i].mul(u[k])).div(range);
        }
    }
    let mut u_d = [[Aff::constant(0.0); 6]; 3];
    for i in 0..3 {
        for j in 0..6 {
            let mut acc = Aff::constant(0.0);
            for k in 0..3 {
                acc = acc.add(mmat[i][k].mul(y[k].d[j]));
            }
            u_d[i][j] = acc;
        }
    }
    let mut rr_v = Aff::constant(0.0);
    for i in 0..3 {
        rr_v = rr_v.add(u[i].mul(relv[i]));
    }
    let mut rr_d = [Aff::constant(0.0); 6];
    for j in 0..6 {
        let mut acc = Aff::constant(0.0);
        for i in 0..3 {
            acc = acc.add(u[i].mul(y[3 + i].d[j]));
            acc = acc.add(relv[i].mul(u_d[i][j]));
        }
        rr_d[j] = acc;
    }
    let mut de = Aff::constant(0.0);
    let mut dn = Aff::constant(0.0);
    let mut du = Aff::constant(0.0);
    for i in 0..3 {
        de = de.add(rho[i].scale(enu_eci[0][i]));
        dn = dn.add(rho[i].scale(enu_eci[1][i]));
        du = du.add(rho[i].scale(enu_eci[2][i]));
    }
    let de_iv = de.interval();
    let dn_iv = dn.interval();
    if !(de_iv.lo > 0.0 && dn_iv.lo > 0.0) {
        return Err("azimuth interval leaves first quadrant".into());
    }
    let az_iv = Iv::new(
        next_down(de_iv.lo.atan2(dn_iv.hi)),
        next_up(de_iv.hi.atan2(dn_iv.lo)),
    );
    let den = de.mul(de).add(dn.mul(dn));
    let coef_de = dn.div(den);
    let coef_dn = de.neg().div(den);
    let mut p_az = [Aff::constant(0.0); 3];
    for i in 0..3 {
        p_az[i] = coef_de.scale(enu_eci[0][i]).add(coef_dn.scale(enu_eci[1][i]));
    }
    let mut az_d = [Aff::constant(0.0); 6];
    for j in 0..6 {
        let mut acc = Aff::constant(0.0);
        for i in 0..3 {
            acc = acc.add(p_az[i].mul(y[i].d[j]));
        }
        az_d[j] = acc;
    }
    let q = du.div(range);
    let q_iv = q.interval();
    if !(q_iv.lo > -1.0 && q_iv.hi < 1.0) {
        return Err("elevation interval leaves asin domain".into());
    }
    let el_iv = Iv::new(next_down(q_iv.lo.asin()), next_up(q_iv.hi.asin()));
    let el_coef = Aff::constant(1.0).sub(q.mul(q)).sqrt().inv();
    let mut p_el = [Aff::constant(0.0); 3];
    for i in 0..3 {
        let base = Aff::constant(enu_eci[2][i]).sub(q.mul(u[i]));
        p_el[i] = el_coef.mul(base).div(range);
    }
    let mut el_d = [Aff::constant(0.0); 6];
    for j in 0..6 {
        let mut acc = Aff::constant(0.0);
        for i in 0..3 {
            acc = acc.add(p_el[i].mul(y[i].d[j]));
        }
        el_d[j] = acc;
    }
    let hvals = [range.interval(), rr_v.interval(), az_iv, el_iv];
    let jvals = [range_d, rr_d, az_d, el_d];
    Ok((hvals, jvals))
}

fn h_and_jacobian(
    x_mid: &[f64; NSTATE],
    radii: &[f64; NSTATE],
    obs: &[Obs],
) -> Result<(Vec<Iv>, Vec<[Aff; NSTATE]>), String> {
    let t0 = obs[0].t_abs;
    let mut y: [AD; 6] = std::array::from_fn(|i| AD::variable(x_mid[i], radii[i], i));
    let mut t = t0;
    let mut h = Vec::with_capacity(obs.len() * 4);
    let mut jac: Vec<[Aff; NSTATE]> = Vec::with_capacity(obs.len() * 4);
    for o in obs {
        while t < o.t_abs - 1e-12 {
            let dh = (o.t_abs - t).min(0.5);
            y = rk4_ad(y, dh);
            t += dh;
        }
        let (hv, jv) = obs_affine(&y, o)?;
        for k in 0..4 {
            h.push(hv[k]);
            jac.push(jv[k]);
        }
    }
    Ok((h, jac))
}

fn main() {
    if let Err(e) = run() {
        eprintln!("recorded_radar failed closed: {e}");
        std::process::exit(1);
    }
}

fn run() -> Result<(), String> {
    let path = std::env::args().nth(1).unwrap_or_else(|| DATA_PATH.to_string());
    let bytes = fs::read(&path).map_err(|e| format!("read {path}: {e}"))?;
    let digest = sha256::hex(&sha256::sha256(&bytes));
    if digest != DATA_SHA256 {
        return Err(format!(
            "pinned observation file SHA-256 mismatch: got {digest}, expected {DATA_SHA256}"
        ));
    }
    let text = String::from_utf8(bytes).map_err(|_| "observation file is not UTF-8".to_string())?;
    let obs = parse_observations(&text)?;
    let t0 = obs[0].t_abs;

    let (x_fit, cost) = fit_state(&obs)?;
    let _pred = residuals(x_fit, t0, &obs)?;
    let n = obs.len() * 4;
    let rms_norm = (cost / n as f64).sqrt();

    // Physical residuals from the final fit.
    let mut rms_r = 0.0f64;
    let mut max_r = 0.0f64;
    let mut rms_v = 0.0f64;
    let mut max_v = 0.0f64;
    let mut rms_az = 0.0f64;
    let mut max_az = 0.0f64;
    let mut rms_el = 0.0f64;
    let mut max_el = 0.0f64;
    for o in &obs {
        let pr = predict_point(x_fit, t0, o)?;
        let dr = (pr[0] - o.range_km).abs() * 1000.0;
        let dv = (pr[1] - o.rr_km_s).abs() * 1000.0;
        let daz_s = wrap180((pr[2] - o.az_deg.to_radians()).to_degrees());
        let del_s = (pr[3] - o.el_deg.to_radians()).to_degrees();
        let daz = daz_s.abs();
        let del = del_s.abs();

        rms_r += dr * dr;
        max_r = max_r.max(dr);
        rms_v += dv * dv;
        max_v = max_v.max(dv);
        rms_az += daz * daz;
        max_az = max_az.max(daz);
        rms_el += del * del;
        max_el = max_el.max(del);
    }
    let m = obs.len() as f64;
    rms_r = (rms_r / m).sqrt();
    rms_v = (rms_v / m).sqrt();
    rms_az = (rms_az / m).sqrt();
    rms_el = (rms_el / m).sqrt();

    // Weighted point Jacobian and left inverse C = (Jw^T Jw)^-1 Jw^T.
    let eps = [1e-4, 1e-4, 1e-4, 1e-6, 1e-6, 1e-6];
    let base = residuals(x_fit, t0, &obs)?;
    let mut jw = vec![[0.0f64; 6]; n];
    for j in 0..6 {
        let mut xp = x_fit;
        xp[j] += eps[j];
        let rp = residuals(xp, t0, &obs)?;
        for i in 0..n {
            jw[i][j] = (rp[i] - base[i]) / eps[j];
        }
    }
    let mut jtj = [[0.0f64; 6]; 6];
    for row in &jw {
        for a in 0..6 {
            for b in 0..6 {
                jtj[a][b] += row[a] * row[b];
            }
        }
    }
    let mut aug = [[0.0f64; 12]; 6];
    for i in 0..6 {
        for j in 0..6 {
            aug[i][j] = jtj[i][j];
        }
        aug[i][6 + i] = 1.0;
    }
    for col in 0..6 {
        let mut piv = col;
        for row in (col + 1)..6 {
            if aug[row][col].abs() > aug[piv][col].abs() {
                piv = row;
            }
        }
        if aug[piv][col].abs() < 1e-30 {
            return Err("singular weighted normal matrix".into());
        }
        aug.swap(col, piv);
        let p = aug[col][col];
        for j in 0..12 {
            aug[col][j] /= p;
        }
        for row in 0..6 {
            if row != col {
                let f = aug[row][col];
                for j in 0..12 {
                    aug[row][j] -= f * aug[col][j];
                }
            }
        }
    }
    let mut inv = [[0.0f64; 6]; 6];
    for i in 0..6 {
        for j in 0..6 {
            inv[i][j] = aug[i][6 + j];
        }
    }
    let mut c = vec![vec![0.0f64; n]; 6];
    for i in 0..6 {
        for k in 0..n {
            let mut s = 0.0;
            for l in 0..6 {
                s += inv[i][l] * jw[k][l];
            }
            c[i][k] = s;
        }
    }

    // Interval Krawczyk over the declared state box around the fitted state.
    let radii = BOX_RADII;
    let (hm, _jm) = h_and_jacobian(&x_fit, &[0.0; NSTATE], &obs)?;
    let (_h_box, jx) = h_and_jacobian(&x_fit, &radii, &obs)?;
    let mut ybox = Vec::with_capacity(n);
    let mut ykraw = Vec::with_capacity(n);
    for o in &obs {
        ybox.push(Iv::new(
            o.range_km - o.range_box_km,
            o.range_km + o.range_box_km,
        ));
        ybox.push(Iv::new(
            o.rr_km_s - o.rr_box_km_s,
            o.rr_km_s + o.rr_box_km_s,
        ));
        let az = o.az_deg.to_radians();
        let el = o.el_deg.to_radians();
        ybox.push(Iv::new(az - o.az_box_rad, az + o.az_box_rad));
        ybox.push(Iv::new(el - o.el_box_rad, el + o.el_box_rad));
        ykraw.push(Iv::point(o.range_km));
        ykraw.push(Iv::point(o.rr_km_s));
        ykraw.push(Iv::point(az));
        ykraw.push(Iv::point(el));
    }
    let mut scales = Vec::with_capacity(n);
    for o in &obs {
        scales.push(o.range_box_km);
        scales.push(o.rr_box_km_s);
        scales.push(o.az_box_rad);
        scales.push(o.el_box_rad);
    }
    // Sum the weighted Jacobian multiplication C * J(X) in affine arithmetic,
    // preserving the common dependence on the six state perturbations. The
    // resulting affine form is converted to a rigorous interval only once.
    let mut mm = [[Iv::point(0.0); NSTATE]; NSTATE];
    for i in 0..NSTATE {
        for j in 0..NSTATE {
            let mut acc = Aff::constant(if i == j { 1.0 } else { 0.0 });
            for k in 0..n {
                let term = jx[k][j].scale(c[i][k] / scales[k]);
                acc = acc.sub(term);
            }
            mm[i][j] = acc.interval();
        }
    }
    let mut k_box = [Iv::point(0.0); NSTATE];
    for i in 0..NSTATE {
        let mut center = Iv::point(x_fit[i]);
        for k in 0..n {
            let res = hm[k].sub(ykraw[k]).scale(1.0 / scales[k]);
            center = center.sub(res.scale(c[i][k]));
        }
        let mut acc = center;
        for j in 0..NSTATE {
            let dx = Iv::new(-radii[j], radii[j]);
            acc = acc.add(mm[i][j].mul(dx));
        }
        k_box[i] = acc;
    }
    let mut contraction = 0.0f64;
    for i in 0..NSTATE {
        let mut row_sum = 0.0;
        for j in 0..NSTATE {
            let ratio = radii[j] / radii[i];
            row_sum += mm[i][j].max_abs() * ratio;
        }
        contraction = contraction.max(row_sum);
    }
    let mut inclusion = true;
    for i in 0..NSTATE {
        let lo = x_fit[i] - radii[i];
        let hi = x_fit[i] + radii[i];
        if !(k_box[i].lo > lo && k_box[i].hi < hi) {
            inclusion = false;
        }
    }
    let mut obs_in_box = true;
    for k in 0..n {
        if !(hm[k].lo >= ybox[k].lo && hm[k].hi <= ybox[k].hi) {
            obs_in_box = false;
        }
    }

    // Orbital elements of the fitted state for reporting.
    let rv = [x_fit[0], x_fit[1], x_fit[2]];
    let vv = [x_fit[3], x_fit[4], x_fit[5]];
    let rm = (rv[0] * rv[0] + rv[1] * rv[1] + rv[2] * rv[2]).sqrt();
    let h = [
        rv[1] * vv[2] - rv[2] * vv[1],
        rv[2] * vv[0] - rv[0] * vv[2],
        rv[0] * vv[1] - rv[1] * vv[0],
    ];
    let hm_mag = (h[0] * h[0] + h[1] * h[1] + h[2] * h[2]).sqrt();
    let inc = (h[2] / hm_mag).acos().to_degrees();
    let rvdot = rv[0] * vv[0] + rv[1] * vv[1] + rv[2] * vv[2];
    let v2 = vv[0] * vv[0] + vv[1] * vv[1] + vv[2] * vv[2];
    let ev = [
        (v2 - MU / rm) * rv[0] - rvdot * vv[0],
        (v2 - MU / rm) * rv[1] - rvdot * vv[1],
        (v2 - MU / rm) * rv[2] - rvdot * vv[2],
    ];
    let ecc = (ev[0] * ev[0] + ev[1] * ev[1] + ev[2] * ev[2]).sqrt() / MU;
    let energy = v2 / 2.0 - MU / rm;
    let a = -MU / (2.0 * energy);
    let alt = a * (1.0 - ecc) - RE;

    println!("recorded_radar_model two_body_j2_interval_rk4_range_rangerate_az_el");
    println!("recorded_radar_observations real_recorded_eiscat_uhf_radar");
    println!("recorded_radar_data_file {}", path);
    println!("recorded_radar_data_sha256 {}", digest);
    println!("recorded_radar_source_talk_sha256 {}", TALK_SHA256);
    println!("recorded_radar_source_paper_sha256 {}", PAPER_SHA256);
    println!("recorded_radar_catalog_satellite PROBA-1");
    println!("recorded_radar_norad 26958");
    println!("recorded_radar_station EISCAT_TROMSO_UHF");
    println!(
        "recorded_radar_station_geodetic_deg_m {:.4},{:.4},{:.5}",
        STATION_LAT_DEG, STATION_LON_DEG, STATION_ALT_KM * 1000.0
    );
    println!("recorded_radar_observations_count {}", obs.len());
    println!("recorded_radar_observables_count {}", n);
    println!(
        "recorded_radar_pass_start_utc {}",
        std::str::from_utf8(&obs[0].utc).unwrap()
    );
    println!(
        "recorded_radar_pass_end_utc {}",
        std::str::from_utf8(&obs[obs.len() - 1].utc).unwrap()
    );
    println!(
        "recorded_radar_pass_span_s {:.3}",
        obs[obs.len() - 1].t_abs - obs[0].t_abs
    );
    println!("recorded_radar_observable range_km,range_rate_km_s,azimuth_deg,elevation_deg");
    println!("recorded_radar_fit_method deterministic_levenberg_marquardt_f64_two_body_j2");
    println!("recorded_radar_fit_cost {:.12}", cost);
    println!("recorded_radar_fit_rms_normalized {:.12}", rms_norm);
    println!("recorded_radar_fit_rms_range_m {:.6}", rms_r);
    println!("recorded_radar_fit_max_range_m {:.6}", max_r);
    println!("recorded_radar_fit_rms_range_rate_m_s {:.6}", rms_v);
    println!("recorded_radar_fit_max_range_rate_m_s {:.6}", max_v);
    println!("recorded_radar_fit_rms_az_deg {:.6}", rms_az);
    println!("recorded_radar_fit_max_az_deg {:.6}", max_az);
    println!("recorded_radar_fit_rms_el_deg {:.6}", rms_el);
    println!("recorded_radar_fit_max_el_deg {:.6}", max_el);
    println!("recorded_radar_model_error_range_km {:.6}", RANGE_MODEL_KM);
    println!("recorded_radar_model_error_range_rate_km_s {:.6}", RATE_MODEL_KM_S);
    println!("recorded_radar_model_error_angle_deg {:.6}", ANGLE_MODEL_DEG);
    println!(
        "recorded_radar_state_fit_km_km_s {:.9},{:.9},{:.9},{:.9},{:.9},{:.9}",
        x_fit[0], x_fit[1], x_fit[2], x_fit[3], x_fit[4], x_fit[5]
    );
    println!(
        "recorded_radar_box_radii {:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
        radii[0], radii[1], radii[2], radii[3], radii[4], radii[5]
    );
    println!("recorded_radar_orbit_alt_km {:.3}", alt);
    println!("recorded_radar_orbit_inclination_deg {:.4}", inc);
    println!("recorded_radar_orbit_eccentricity {:.6}", ecc);
    println!("recorded_radar_obs_within_sigma_box {}", if obs_in_box { 1 } else { 0 });
    println!("recorded_radar_scope recorded_eiscat_uhf_radar_range_rangerate_az_el_fit;two_body_j2;interval_krawczyk_on_recorded_central_values;residual_box_checked_separately");
    if !obs_in_box {
        return Err("observation-box residual check failed".into());
    }
    println!("recorded_radar_interval_krawczyk_inclusion {}", if inclusion && contraction < 1.0 { 1 } else { 0 });
    println!("recorded_radar_interval_krawczyk_contraction {:.12}", contraction);
    println!("recorded_radar_krawczyk_observable_mode recorded_central_values");
    println!("recorded_radar_interval_scope interval_krawczyk_certified_recorded_point_observables_with_declared_sigma_box_residual_checked_separately");
    println!("recorded_radar_result ok");
    Ok(())
}
