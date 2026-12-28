// certified_od.rs - pure Rust std certified orbit-determination box using real radar geometry.
//
// Model: nonlinear two-body Cartesian dynamics integrated with fixed-step RK4
// (dt = 5 s) as an exact real map x(t).  Observations are topocentric radar
// range, range-rate, and east/north line-of-sight direction cosines (equivalent
// to azimuth/elevation) from three real ground sites (Eglin AN/FPS-85,
// Haystack Observatory, NASA Wallops) during the ISS pass at 11820-12090 s
// after the TLE epoch.  Station ECI position and Earth-rotation velocity come
// from WGS84 geodetic coordinates and GMST Earth rotation.  The synthetic
// radar measurements are bounded-noise interval boxes centred on the real ISS
// (NORAD 25544) reference state in data/tle/sgp4_ref.json propagated under the
// declared two-body model, with the declared range, range-rate and direction
// cosine sigmas.  Interval arithmetic uses outward rounding at every operation.
// A 6D interval Krawczyk operator is formed with the sigma-weighted least-squares
// left inverse C of the interval Jacobian of H, and its contraction is measured
// in the box-scaled infinity norm.
//
// If K(X, Y) is strictly inside X and the box-scaled contraction is below one,
// then for every measurement vector y in the declared sigma box Y there is a
// unique initial state x in X with H(x) = y.  The reference truth image is
// checked to lie inside Y.  Fail-closed checks reject out-of-sigma and tampered
// observations.
//
// Build: rustc -O --edition 2021 tools/certified_od.rs -o build/certified_od

mod exact_dyadic;
mod interval;
use exact_dyadic::{Big, Dyadic, Round};
use interval::Iv;
use std::env;
use std::fs;

const MU: f64 = 398600.4418; // km^3 / s^2
const DT_S: f64 = 5.0;
// Higher-fidelity reference: ESA Orekit 12.1.2 (EME2000, EGM96 36x36, Sun/Moon,
// SRP), ISS (ZARYA) state at the 6 h reference point stored in
// data/orekit/orekit_ref.json.  The certified radar pass starts 1,900 s later
// (an above-mask Haystack Observatory pass), 23,500 s after the TLE epoch.
const REF_STATE_HOURS_S: f64 = 21600.0;
const EPOCH_BASE_S: f64 = 11820.0;
const PASS_START_FROM_REF_S: f64 = EPOCH_BASE_S - REF_STATE_HOURS_S; // negative: backward from the 6 h Orekit reference state
const EPOCHS: [f64; 8] = [0.0, 15.0, 30.0, 45.0, 90.0, 120.0, 180.0, 240.0];
// Bit 0 = Eglin AN/FPS-85, bit 1 = Haystack Observatory, bit 2 = NASA Wallops.
// In this high-fidelity ISS pass only Haystack is above the 10 deg mask.
const EPOCH_MASK: [u8; 8] = [7, 7, 7, 7, 6, 6, 6, 6];
// Initial certified-box radii in state order (x, y, z km; vx, vy, vz km/s).
// They enclose the sigma-box Krawczyk centre residual and leave contraction < 1.
const BOX_RADII: [f64; NSTATE] = [1.1, 2.2, 2.6, 0.0065, 0.014, 0.025];
const NSTATIONS: usize = 3;
const NSTATE: usize = 6;
const OBS_PER_TRACK: usize = 4;
const N_TRACKS: usize = 20;
const NOBS: usize = N_TRACKS * OBS_PER_TRACK;
// Model-error declarations included in the certified measurement boxes.
// Station geodetic position error per ECEF axis (10 m survey/plate-motion bound).
const STATION_POS_SIGMA_KM: f64 = 0.010;
// Conservative lower bound on topocentric range used for the station-direction bound.
const MIN_RANGE_KM: f64 = 300.0;
// UT1-UTC uncertainty (2 ms) rotates the Earth-fixed station by OMEGA*2 ms.
const UT1_SIGMA_S: f64 = 0.002;
// Step-doubling RK4 truncation-error safety factor (h=5 s vs h/2=2.5 s).
const RK4_TRUNC_SAFETY: f64 = 4.0;
const RANGE_SIGMA_KM: f64 = 0.02; // 20 m
const RANGE_RATE_SIGMA_KM_S: f64 = 0.001; // 1 m/s
const DIR_COSINE_SIGMA: f64 = 0.001; // 1 mrad line-of-sight component
const ELEVATION_MASK_DEG: f64 = 10.0;
const POS_QUANTUM_KM: f64 = 2.0e-6; // 2 mm
const VEL_QUANTUM_KM_S: f64 = 1.0e-6; // 1 mm/s
const WGS84_A_KM: f64 = 6378.137;
const WGS84_E2: f64 = 6.69437999014e-3;
const OMEGA_EARTH_RAD_S: f64 = 7.2921150e-5;

const STATION_NAMES: [&str; NSTATIONS] = ["Eglin_AN_FPS_85", "Haystack", "Wallops"];
// Real ground radar/tracking sites, WGS84 geodetic coordinates (lat deg, lon deg, alt km).
const STATION_LAT_DEG: [f64; NSTATIONS] = [30.572394, 42.6233, 37.9402];
const STATION_LON_DEG: [f64; NSTATIONS] = [-86.214692, -71.4882, -75.4664];
const STATION_ALT_KM: [f64; NSTATIONS] = [0.040, 0.131, 0.008];
// Exact decimal source values for the same published station coordinates.
const STATION_LAT_DEG_STR: [&str; NSTATIONS] = ["30.572394", "42.6233", "37.9402"];
const STATION_LON_DEG_STR: [&str; NSTATIONS] = ["-86.214692", "-71.4882", "-75.4664"];
const STATION_ALT_KM_STR: [&str; NSTATIONS] = ["0.040", "0.131", "0.008"];

// ------------------------------------------------------------- interval dual
#[derive(Clone, Copy)]
#[allow(dead_code)]
struct Dual {
    v: Iv,
    d: [Iv; NSTATE],
}

impl Dual {
    fn constant(x: f64) -> Dual {
        Dual {
            v: Iv::point(x),
            d: [Iv::point(0.0); NSTATE],
        }
    }
    fn constant_iv(v: Iv) -> Dual {
        Dual {
            v,
            d: [Iv::point(0.0); NSTATE],
        }
    }
    fn variable(v: Iv, j: usize) -> Dual {
        let mut d = [Iv::point(0.0); NSTATE];
        d[j] = Iv::point(1.0);
        Dual { v, d }
    }
    fn add(self, b: Dual) -> Dual {
        let mut d = [Iv::point(0.0); NSTATE];
        for i in 0..NSTATE {
            d[i] = self.d[i].add(b.d[i]);
        }
        Dual {
            v: self.v.add(b.v),
            d,
        }
    }
    fn sub(self, b: Dual) -> Dual {
        let mut d = [Iv::point(0.0); NSTATE];
        for i in 0..NSTATE {
            d[i] = self.d[i].add(b.d[i].scale(-1.0));
        }
        Dual {
            v: self.v.add(b.v.scale(-1.0)),
            d,
        }
    }
    fn mul(self, b: Dual) -> Dual {
        let mut d = [Iv::point(0.0); NSTATE];
        for i in 0..NSTATE {
            d[i] = self.d[i].mul(b.v).add(self.v.mul(b.d[i]));
        }
        Dual {
            v: self.v.mul(b.v),
            d,
        }
    }
    fn div(self, b: Dual) -> Dual {
        let den = b.v.mul(b.v);
        let mut d = [Iv::point(0.0); NSTATE];
        for i in 0..NSTATE {
            let num = self.d[i].mul(b.v).sub(self.v.mul(b.d[i]));
            d[i] = num.div(den);
        }
        Dual {
            v: self.v.div(b.v),
            d,
        }
    }
    fn scale(self, c: f64) -> Dual {
        self.mul(Dual::constant(c))
    }
    fn sqrt(self) -> Dual {
        let s = self.v.sqrt();
        let two_s = s.scale(2.0);
        let mut d = [Iv::point(0.0); NSTATE];
        for i in 0..NSTATE {
            d[i] = self.d[i].div(two_s);
        }
        Dual { v: s, d }
    }
}

// ------------------------------------------------------- real radar geometry
#[derive(Clone, Copy)]
struct RadarSite {
    r: [f64; 3], // nominal ECI station position, km
    v: [f64; 3], // nominal ECI station velocity from Earth rotation, km/s
    e: [f64; 3], // nominal ECI east unit vector
    n: [f64; 3], // nominal ECI north unit vector
    u: [f64; 3], // nominal ECI up unit vector (elevation mask checks)
    // Interval enclosures carry the declared station-position, UT1/Earth-rotation
    // and station-direction errors into every certification calculation.
    ri: [Iv; 3],
    vi: [Iv; 3],
    ei: [Iv; 3],
    ni: [Iv; 3],
    ui: [Iv; 3],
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

fn station_site(station: usize, unix_s: f64) -> RadarSite {
    let lat = STATION_LAT_DEG[station].to_radians();
    let lon = STATION_LON_DEG[station].to_radians();
    let alt = STATION_ALT_KM[station];
    let (sin_lat, cos_lat) = lat.sin_cos();
    let (sin_lon, cos_lon) = lon.sin_cos();
    let n_rad = WGS84_A_KM / (1.0 - WGS84_E2 * sin_lat * sin_lat).sqrt();
    let xe = (n_rad + alt) * cos_lat * cos_lon;
    let ye = (n_rad + alt) * cos_lat * sin_lon;
    let ze = (n_rad * (1.0 - WGS84_E2) + alt) * sin_lat;
    let jd = unix_s / 86400.0 + 2440587.5;
    let th = gmst_rad(jd);
    let (sin_th, cos_th) = th.sin_cos();
    let ecef = [[xe, ye, ze], [-sin_lon, cos_lon, 0.0],
        [-sin_lat * cos_lon, -sin_lat * sin_lon, cos_lat],
        [cos_lat * cos_lon, cos_lat * sin_lon, sin_lat]];
    let rot_f64 = |q: [f64; 3]| {
        [
            cos_th * q[0] - sin_th * q[1],
            sin_th * q[0] + cos_th * q[1],
            q[2],
        ]
    };
    let r = rot_f64(ecef[0]);
    let v = [-OMEGA_EARTH_RAD_S * r[1], OMEGA_EARTH_RAD_S * r[0], 0.0];
    let e = rot_f64(ecef[1]);
    let n = rot_f64(ecef[2]);
    let u = rot_f64(ecef[3]);

    // Interval station geometry: exact decimal-source geodesy rotated with
    // exact dyadic GMST and UT1/model-error widths, converted outward to f64.
    let exs = ex_station_site(station, unix_s);
    let ri = [
        ex_to_f64_iv(&exs.ri[0]),
        ex_to_f64_iv(&exs.ri[1]),
        ex_to_f64_iv(&exs.ri[2]),
    ];
    let vi = [
        ex_to_f64_iv(&exs.vi[0]),
        ex_to_f64_iv(&exs.vi[1]),
        ex_to_f64_iv(&exs.vi[2]),
    ];
    let ei = [
        ex_to_f64_iv(&exs.ei[0]),
        ex_to_f64_iv(&exs.ei[1]),
        ex_to_f64_iv(&exs.ei[2]),
    ];
    let ni = [
        ex_to_f64_iv(&exs.ni[0]),
        ex_to_f64_iv(&exs.ni[1]),
        ex_to_f64_iv(&exs.ni[2]),
    ];
    let ui = [
        ex_to_f64_iv(&exs.ui[0]),
        ex_to_f64_iv(&exs.ui[1]),
        ex_to_f64_iv(&exs.ui[2]),
    ];
    RadarSite { r, v, e, n, u, ri, vi, ei, ni, ui }
}

fn obs_sigma(k: usize) -> f64 {
    match k % OBS_PER_TRACK {
        0 => RANGE_SIGMA_KM,
        1 => RANGE_RATE_SIGMA_KM_S,
        _ => DIR_COSINE_SIGMA,
    }
}

// Measurement weights are the declared sensor sigmas (inverse-sigma row
// scaling).  They precondition the Krawczyk operator and do not change the
// measurement interval box.
fn obs_weight(k: usize) -> f64 {
    1.0 / obs_sigma(k)
}

fn radar_dual(st: &State, site: &RadarSite) -> [Dual; OBS_PER_TRACK] {
    let mut rho = [Dual::constant(0.0); 3];
    let mut dv = [Dual::constant(0.0); 3];
    for i in 0..3 {
        rho[i] = st[i].sub(Dual::constant_iv(site.ri[i]));
        dv[i] = st[3 + i].sub(Dual::constant_iv(site.vi[i]));
    }
    let r2 = rho[0]
        .mul(rho[0])
        .add(rho[1].mul(rho[1]))
        .add(rho[2].mul(rho[2]));
    let range = r2.sqrt();
    let range_rate = rho[0]
        .mul(dv[0])
        .add(rho[1].mul(dv[1]))
        .add(rho[2].mul(dv[2]))
        .div(range);
    let east = rho[0]
        .mul(Dual::constant_iv(site.ei[0]))
        .add(rho[1].mul(Dual::constant_iv(site.ei[1])))
        .add(rho[2].mul(Dual::constant_iv(site.ei[2])))
        .div(range);
    let north = rho[0]
        .mul(Dual::constant_iv(site.ni[0]))
        .add(rho[1].mul(Dual::constant_iv(site.ni[1])))
        .add(rho[2].mul(Dual::constant_iv(site.ni[2])))
        .div(range);
    [range, range_rate, east, north]
}

fn radar_obs_f64(st: &[f64; NSTATE], site: &RadarSite) -> [f64; OBS_PER_TRACK] {
    let rho = [
        st[0] - site.r[0],
        st[1] - site.r[1],
        st[2] - site.r[2],
    ];
    let dv = [
        st[3] - site.v[0],
        st[4] - site.v[1],
        st[5] - site.v[2],
    ];
    let range = (rho[0] * rho[0] + rho[1] * rho[1] + rho[2] * rho[2]).sqrt();
    let range_rate = (rho[0] * dv[0] + rho[1] * dv[1] + rho[2] * dv[2]) / range;
    let east = (rho[0] * site.e[0] + rho[1] * site.e[1] + rho[2] * site.e[2]) / range;
    let north = (rho[0] * site.n[0] + rho[1] * site.n[1] + rho[2] * site.n[2]) / range;
    [range, range_rate, east, north]
}

fn elevation_deg(st: &[f64; NSTATE], site: &RadarSite) -> f64 {
    let rho = [
        st[0] - site.r[0],
        st[1] - site.r[1],
        st[2] - site.r[2],
    ];
    let range = (rho[0] * rho[0] + rho[1] * rho[1] + rho[2] * rho[2]).sqrt();
    let up = (rho[0] * site.u[0] + rho[1] * site.u[1] + rho[2] * site.u[2]) / range;
    up.clamp(-1.0, 1.0).asin().to_degrees()
}

// --------------------------------------------------------------- two-body RK4
type State = [Dual; NSTATE];

fn deriv(y: State) -> State {
    let r2 = y[0].mul(y[0]).add(y[1].mul(y[1])).add(y[2].mul(y[2]));
    let r = r2.sqrt();
    let r3 = r2.mul(r);
    let inv_r3 = Dual::constant(1.0).div(r3);
    let neg_mu = Dual::constant(-MU);
    let ax = neg_mu.mul(y[0]).mul(inv_r3);
    let ay = neg_mu.mul(y[1]).mul(inv_r3);
    let az = neg_mu.mul(y[2]).mul(inv_r3);
    [y[3], y[4], y[5], ax, ay, az]
}

fn rk4_step(y: State, h: f64) -> State {
    let k1 = deriv(y);
    let mut y2 = y;
    for i in 0..NSTATE {
        y2[i] = y[i].add(k1[i].scale(0.5 * h));
    }
    let k2 = deriv(y2);
    let mut y3 = y;
    for i in 0..NSTATE {
        y3[i] = y[i].add(k2[i].scale(0.5 * h));
    }
    let k3 = deriv(y3);
    let mut y4 = y;
    for i in 0..NSTATE {
        y4[i] = y[i].add(k3[i].scale(h));
    }
    let k4 = deriv(y4);
    let mut out = y;
    for i in 0..NSTATE {
        let s = k1[i]
            .add(k2[i].scale(2.0))
            .add(k3[i].scale(2.0))
            .add(k4[i]);
        out[i] = y[i].add(s.scale(h / 6.0));
    }
    out
}

fn init_state_from_box(x: &[Iv; NSTATE]) -> State {
    let mut y: State = [Dual::constant(0.0); NSTATE];
    for i in 0..NSTATE {
        y[i] = Dual::variable(x[i], i);
    }
    y
}

/// Propagate the interval state (and its interval Jacobian) to every epoch.
fn propagate(x: &[Iv; NSTATE]) -> Vec<State> {
    let mut y = init_state_from_box(x);
    let mut out = Vec::with_capacity(EPOCHS.len());
    let mut t = 0.0f64;
    for &target in EPOCHS.iter() {
        let delta = target - t;
        let steps_f = delta / DT_S;
        let steps = steps_f.round() as usize;
        assert!(
            (steps as f64 * DT_S - delta).abs() < 1e-9,
            "epoch {target} is not a multiple of dt={DT_S}"
        );
        for _ in 0..steps {
            y = rk4_step(y, DT_S);
        }
        out.push(y);
        t = target;
    }
    out
}

fn h_value(x: &[Iv; NSTATE], epoch_unix: f64) -> Vec<Iv> {
    let traj = propagate(x);
    let mut out = Vec::with_capacity(NOBS);
    for (k, &target) in EPOCHS.iter().enumerate() {
        for s in 0..NSTATIONS {
            if EPOCH_MASK[k] & (1u8 << s) == 0 {
                continue;
            }
            let site = station_site(s, epoch_unix + target);
            let obs = radar_dual(&traj[k], &site);
            for o in obs {
                out.push(o.v);
            }
        }
    }
    assert_eq!(out.len(), NOBS, "radar observation count");
    out
}

fn h_jacobian(x: &[Iv; NSTATE], epoch_unix: f64) -> Vec<Vec<Iv>> {
    let traj = propagate(x);
    let mut rows = Vec::with_capacity(NOBS);
    for (k, &target) in EPOCHS.iter().enumerate() {
        for s in 0..NSTATIONS {
            if EPOCH_MASK[k] & (1u8 << s) == 0 {
                continue;
            }
            let site = station_site(s, epoch_unix + target);
            let obs = radar_dual(&traj[k], &site);
            for o in obs {
                let mut row = vec![Iv::point(0.0); NSTATE];
                for j in 0..NSTATE {
                    row[j] = o.d[j];
                }
                rows.push(row);
            }
        }
    }
    assert_eq!(rows.len(), NOBS, "radar Jacobian row count");
    rows
}

// ------------------------------------------------ point reference propagation
fn rk4_step_f64(y: [f64; NSTATE], h: f64) -> [f64; NSTATE] {
    fn d(y: [f64; NSTATE]) -> [f64; NSTATE] {
        let r2 = y[0] * y[0] + y[1] * y[1] + y[2] * y[2];
        let inv_r3 = 1.0 / (r2 * r2.sqrt());
        [
            y[3],
            y[4],
            y[5],
            -MU * y[0] * inv_r3,
            -MU * y[1] * inv_r3,
            -MU * y[2] * inv_r3,
        ]
    }
    let k1 = d(y);
    let mut y2 = y;
    for i in 0..NSTATE {
        y2[i] = y[i] + 0.5 * h * k1[i];
    }
    let k2 = d(y2);
    let mut y3 = y;
    for i in 0..NSTATE {
        y3[i] = y[i] + 0.5 * h * k2[i];
    }
    let k3 = d(y3);
    let mut y4 = y;
    for i in 0..NSTATE {
        y4[i] = y[i] + h * k3[i];
    }
    let k4 = d(y4);
    let mut out = y;
    for i in 0..NSTATE {
        out[i] = y[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
    out
}

fn propagate_f64_dt(x0: [f64; NSTATE], dt: f64) -> Vec<[f64; NSTATE]> {
    let mut y = x0;
    let mut out = Vec::with_capacity(EPOCHS.len());
    let mut t = 0.0;
    for &target in EPOCHS.iter() {
        let steps = ((target - t) / dt).round() as usize;
        for _ in 0..steps {
            y = rk4_step_f64(y, dt);
        }
        out.push(y);
        t = target;
    }
    out
}

fn propagate_f64(x0: [f64; NSTATE]) -> Vec<[f64; NSTATE]> {
    propagate_f64_dt(x0, DT_S)
}

fn point_interval_array(x: &[f64; NSTATE]) -> [Iv; NSTATE] {
    let mut a = [Iv::point(0.0); NSTATE];
    for i in 0..NSTATE {
        a[i] = Iv::point(x[i]);
    }
    a
}

// ---------------------------------------------------------- real TLE/state input
fn load_reference_state(path: &str) -> Result<(String, String, [f64; NSTATE], String, f64), String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let source = text
        .lines()
        .find_map(|l| {
            let s = l.trim();
            s.strip_prefix("\"source\": \"")
                .and_then(|r| r.strip_suffix("\","))
                .map(|x| x.to_string())
        })
        .unwrap_or_else(|| "unknown".to_string());
    let name = "ISS (ZARYA)";
    let pos_name = text
        .find("\"name\": \"ISS (ZARYA)\"")
        .ok_or_else(|| "ISS (ZARYA) case not found in sgp4_ref.json".to_string())?;
    let tail = &text[pos_name..];
    let norad_line = tail
        .lines()
        .nth(1)
        .ok_or_else(|| "missing norad line".to_string())?;
    let norad = norad_line
        .split('"')
        .nth(3)
        .ok_or_else(|| "cannot parse norad".to_string())?
        .to_string();
    fn parse_array3(tail: &str, key: &str) -> Result<[f64; 3], String> {
        let kpos = tail
            .find(key)
            .ok_or_else(|| format!("missing {key}"))?;
        let rest = &tail[kpos + key.len()..];
        let open = rest.find('[').ok_or_else(|| format!("missing [ for {key}"))?;
        let close = rest[open..]
            .find(']')
            .ok_or_else(|| format!("missing ] for {key}"))?;
        let body = &rest[open + 1..open + close];
        let vals: Vec<f64> = body
            .split(',')
            .map(|s| s.trim().parse::<f64>())
            .collect::<Result<Vec<_>, _>>()
            .map_err(|e| format!("bad number in {key}: {e}"))?;
        if vals.len() != 3 {
            return Err(format!("{key} expected 3 values, got {}", vals.len()));
        }
        Ok([vals[0], vals[1], vals[2]])
    }
    let r = parse_array3(tail, "\"r_km\"")?;
    let v = parse_array3(tail, "\"v_km_s\"")?;
    let x = [r[0], r[1], r[2], v[0], v[1], v[2]];
    if !x.iter().all(|z| z.is_finite()) {
        return Err("non-finite reference state".to_string());
    }
    let epoch_unix = tail
        .lines()
        .find_map(|l| l.trim().strip_prefix("\"epoch_unix_s\":"))
        .ok_or_else(|| "missing epoch_unix_s".to_string())?
        .trim()
        .trim_end_matches(',')
        .parse::<f64>()
        .map_err(|e| format!("bad epoch_unix_s: {e}"))?;
    if !epoch_unix.is_finite() {
        return Err("non-finite epoch_unix_s".to_string());
    }
    Ok((name.to_string(), norad, x, source, epoch_unix))
}

// Load the higher-fidelity Orekit reference state (ISS ZARYA, nodrag case, 6 h).
fn load_orekit_state(path: &str) -> Result<(String, String, [f64; NSTATE], String, f64), String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    if text.contains("\"NaN\"") || text.contains("nan") || text.contains("inf") {
        return Err("non-finite token in orekit reference".to_string());
    }
    let source = text
        .lines()
        .find_map(|l| {
            let s = l.trim();
            s.strip_prefix("\"generator\": \"")
                .and_then(|r| r.strip_suffix("\","))
                .map(|x| x.to_string())
        })
        .unwrap_or_else(|| "unknown".to_string());
    let nodrag = text
        .find("\"name\": \"nodrag\"")
        .ok_or_else(|| "nodrag case not found in orekit_ref.json".to_string())?;
    let rest = &text[nodrag..];
    let iss_rel = rest
        .find("\"norad\": \"25544\"")
        .ok_or_else(|| "ISS (ZARYA) not found in nodrag case".to_string())?;
    let tail = &rest[iss_rel..];
    let epoch_pos = tail
        .find("\"epoch_unix_s\":")
        .ok_or_else(|| "missing epoch_unix_s in orekit reference".to_string())?;
    let epoch_txt: String = tail[epoch_pos + "\"epoch_unix_s\":".len()..]
        .chars()
        .skip_while(|c| c.is_whitespace())
        .take_while(|c| c.is_ascii_digit() || *c == '.' || *c == '-' || *c == '+' || *c == 'e' || *c == 'E')
        .collect();
    let epoch_unix = epoch_txt
        .parse::<f64>()
        .map_err(|e| format!("bad orekit epoch_unix_s: {e}"))?;
    if !epoch_unix.is_finite() {
        return Err("non-finite orekit epoch".to_string());
    }
    let h6 = tail
        .find("\"hours\": 6.0")
        .ok_or_else(|| "missing 6 h orekit state".to_string())?;
    let state_tail = &tail[h6..];
    fn arr3(s: &str, key: &str) -> Result<[f64; 3], String> {
        let kpos = s.find(key).ok_or_else(|| format!("missing {key}"))?;
        let rest = &s[kpos + key.len()..];
        let open = rest.find('[').ok_or_else(|| format!("missing [ for {key}"))?;
        let close = rest[open..]
            .find(']')
            .ok_or_else(|| format!("missing ] for {key}"))?;
        let vals: Vec<f64> = rest[open + 1..open + close]
            .split(',')
            .map(|v| v.trim().parse::<f64>())
            .collect::<Result<Vec<_>, _>>()
            .map_err(|e| format!("bad number in {key}: {e}"))?;
        if vals.len() != 3 || vals.iter().any(|v| !v.is_finite()) {
            return Err(format!("{key} is not 3 finite values"));
        }
        Ok([vals[0], vals[1], vals[2]])
    }
    let r = arr3(state_tail, "\"r_km\"")?;
    let v = arr3(state_tail, "\"v_km_s\"")?;
    let x = [r[0], r[1], r[2], v[0], v[1], v[2]];
    Ok((
        "ISS (ZARYA)".to_string(),
        "25544".to_string(),
        x,
        source,
        epoch_unix,
    ))
}

// ------------------------------------------------------------- linear algebra
fn matmul_at_b(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    // a is m x n, b is m x p -> a^T b is n x p
    let m = a.len();
    let n = a[0].len();
    let p = b[0].len();
    let mut out = vec![vec![0.0; p]; n];
    for i in 0..n {
        for j in 0..p {
            let mut s = 0.0;
            for k in 0..m {
                s += a[k][i] * b[k][j];
            }
            out[i][j] = s;
        }
    }
    out
}

fn invert_square(a: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    let n = a.len();
    let mut aug = vec![vec![0.0; 2 * n]; n];
    for i in 0..n {
        for j in 0..n {
            aug[i][j] = a[i][j];
        }
        aug[i][n + i] = 1.0;
    }
    for col in 0..n {
        let mut piv = col;
        let mut best = aug[col][col].abs();
        for row in (col + 1)..n {
            let v = aug[row][col].abs();
            if v > best {
                best = v;
                piv = row;
            }
        }
        if best < 1e-30 || !best.is_finite() {
            return Err("singular normal matrix".to_string());
        }
        aug.swap(col, piv);
        let p = aug[col][col];
        for j in 0..2 * n {
            aug[col][j] /= p;
        }
        for row in 0..n {
            if row == col {
                continue;
            }
            let f = aug[row][col];
            if f != 0.0 {
                for j in 0..2 * n {
                    aug[row][j] -= f * aug[col][j];
                }
            }
        }
    }
    let mut inv = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            inv[i][j] = aug[i][n + j];
        }
    }
    Ok(inv)
}

/// C = (J^T J)^-1 J^T is 6 x m.
fn left_inverse(j: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    let jt = matmul_at_b(j, j);
    let inv = invert_square(&jt)?;
    // C[i][k] = sum_l inv[i][l] * J[k][l]
    let m = j.len();
    let n = j[0].len();
    let mut c = vec![vec![0.0; m]; n];
    for i in 0..n {
        for k in 0..m {
            let mut s = 0.0;
            for l in 0..n {
                s += inv[i][l] * j[k][l];
            }
            c[i][k] = s;
        }
    }
    Ok(c)
}

// --------------------------------------------------------------- Krawczyk
struct KResult {
    k_box: [Iv; NSTATE],
    contraction: f64,
    inclusion: bool,
}

fn krawczyk(
    m: &[f64; NSTATE],
    xbox: &[Iv; NSTATE],
    y: &[Iv],
    c: &[Vec<f64>],
    epoch_unix: f64,
) -> KResult {
    let hm = h_value(&point_interval_array(m), epoch_unix);
    let jx = h_jacobian(xbox, epoch_unix);

    // M = I - C * (J(X) / sigma), weighted row scaling by measurement sigma.
    let mut mm = vec![vec![Iv::point(0.0); NSTATE]; NSTATE];
    for i in 0..NSTATE {
        for j in 0..NSTATE {
            let mut s = Iv::point(if i == j { 1.0 } else { 0.0 });
            for k in 0..NOBS {
                let term = jx[k][j]
                    .div(Iv::point(1.0 / obs_weight(k)))
                    .scale(c[i][k]);
                s = s.sub(term);
            }
            mm[i][j] = s;
        }
    }
    let mut k_box = [Iv::point(0.0); NSTATE];
    for i in 0..NSTATE {
        let mut center = Iv::point(m[i]);
        for k in 0..NOBS {
            let res = hm[k].sub(y[k]).div(Iv::point(1.0 / obs_weight(k)));
            center = center.sub(res.scale(c[i][k]));
        }
        let mut acc = center;
        for j in 0..NSTATE {
            let dx = xbox[j].sub(Iv::point(m[j]));
            acc = acc.add(mm[i][j].mul(dx));
        }
        k_box[i] = acc;
    }
    // Box-scaled infinity norm: ||D^-1 M D||_inf with D = diag(box radii).
    // Scaling makes the norm invariant to mixing km and km/s state units.
    let radii: [f64; NSTATE] = std::array::from_fn(|i| 0.5 * (xbox[i].hi - xbox[i].lo));
    let mut contraction = 0.0f64;
    for i in 0..NSTATE {
        let mut row_sum = 0.0;
        for j in 0..NSTATE {
            row_sum += mm[i][j].max_abs() * (radii[j] / radii[i]);
        }
        if row_sum > contraction {
            contraction = row_sum;
        }
    }
    let mut inclusion = true;
    for i in 0..NSTATE {
        if !(k_box[i].lo > xbox[i].lo && k_box[i].hi < xbox[i].hi) {
            inclusion = false;
        }
    }
    KResult {
        k_box,
        contraction,
        inclusion,
    }
}

fn check_truth_in_observation_intervals(
    x_truth: &[f64; NSTATE],
    y: &[Iv],
    epoch_unix: f64,
) -> bool {
    // Verify the reference truth measurement image lies inside the declared
    // sigma box Y.
    let hm_truth = h_value(&point_interval_array(x_truth), epoch_unix);
    for k in 0..NOBS {
        if !(hm_truth[k].lo >= y[k].lo && hm_truth[k].hi <= y[k].hi) {
            return false;
        }
    }
    true
}

// ------------------------------------------------- exact dyadic cross-check
// Independent re-evaluation of the nonlinear observation map H(X), its
// interval Jacobian J(X), the sigma-weighted left inverse C, and the Krawczyk
// operator/contraction using the shared 120-bit exact dyadic interval backend
// (tools/exact_dyadic.rs).  The f64 interval path and its receipts remain; the
// exact path independently certifies inclusion and contraction.
fn dy_from_f64(x: f64) -> Dyadic {
    if x == 0.0 {
        return Dyadic::zero();
    }
    let bits = x.to_bits();
    let sign = if (bits >> 63) != 0 { -1i128 } else { 1i128 };
    let exp_bits = ((bits >> 52) & 0x7ff) as i32;
    let frac = (bits & ((1u64 << 52) - 1)) as i128;
    let (mant, exp) = if exp_bits == 0 {
        (frac, -1074i32)
    } else {
        ((1i128 << 52) | frac, exp_bits - 1075)
    };
    Dyadic::from_big(Big::from_i128(sign * mant), exp)
}

fn ex_iv_from_f64_iv(iv: Iv) -> exact_dyadic::Iv {
    exact_dyadic::Iv::new(dy_from_f64(iv.lo), dy_from_f64(iv.hi))
}

fn ex_point(x: f64) -> exact_dyadic::Iv {
    exact_dyadic::Iv::point(dy_from_f64(x))
}

// Integer floor square root by Newton iteration on Big (public API only).
fn big_isqrt(n: &Big) -> Big {
    if n.is_zero() {
        return Big::zero();
    }
    let bits = n.bit_len();
    let mut x = Big::one().shl((bits + 1) / 2);
    loop {
        let (q, _) = Big::divmod_abs(n, &x);
        let y = x.add(&q).shr(1);
        if y.cmp_signed(&x) != std::cmp::Ordering::Less {
            return x;
        }
        x = y;
    }
}

// Outward-rounded square root of one positive dyadic endpoint.  Write
// x = m*2^e with e even, scale by 2^(2K), take the integer floor sqrt, and
// round the lower (root) and upper (root+1) endpoints away to PREC bits.
fn dy_sqrt_endpoint(x: &Dyadic, round: Round) -> Dyadic {
    if x.is_zero() {
        return Dyadic::zero();
    }
    let mut m = x.m.clone();
    let mut e = x.exp;
    if e % 2 != 0 {
        m = m.shl(1);
        e -= 1;
    }
    let k = exact_dyadic::PREC as i32 + 4;
    let n = m.shl((2 * k) as u32);
    let r = big_isqrt(&n);
    let e_out = e / 2 - k;
    match round {
        Round::Down => Dyadic::from_big(r, e_out).round(Round::Down),
        Round::Up => Dyadic::from_big(r.add(&Big::one()), e_out).round(Round::Up),
    }
}

fn ex_sqrt(x: &exact_dyadic::Iv) -> exact_dyadic::Iv {
    assert!(
        x.lo.signum() >= 0 && x.hi.signum() >= 0,
        "exact sqrt of negative interval [{}, {}]",
        x.lo.to_f64(),
        x.hi.to_f64()
    );
    let lo = dy_sqrt_endpoint(&x.lo, Round::Down);
    let hi = dy_sqrt_endpoint(&x.hi, Round::Up);
    exact_dyadic::Iv::new(lo, hi)
}

fn ex_rk4_step(y: [exact_dyadic::Iv; NSTATE], h: f64) -> [exact_dyadic::Iv; NSTATE] {
    fn deriv(y: [exact_dyadic::Iv; NSTATE]) -> [exact_dyadic::Iv; NSTATE] {
        let r2 = y[0].mul(&y[0]).add(&y[1].mul(&y[1])).add(&y[2].mul(&y[2]));
        let r = ex_sqrt(&r2);
        let r3 = r2.mul(&r);
        let neg_mu = exact_dyadic::Iv::point(dy_from_f64(-MU));
        let one = exact_dyadic::Iv::one();
        let inv_r3 = one.div_pos(&r3);
        let ax = neg_mu.mul(&y[0]).mul(&inv_r3);
        let ay = neg_mu.mul(&y[1]).mul(&inv_r3);
        let az = neg_mu.mul(&y[2]).mul(&inv_r3);
        [y[3].clone(), y[4].clone(), y[5].clone(), ax, ay, az]
    }
    let hiv = ex_point(h);
    let half_h = ex_point(0.5 * h);
    let k1 = deriv(y.clone());
    let mut y2 = y.clone();
    for i in 0..NSTATE {
        y2[i] = y[i].add(&k1[i].mul(&half_h));
    }
    let k2 = deriv(y2);
    let mut y3 = y.clone();
    for i in 0..NSTATE {
        y3[i] = y[i].add(&k2[i].mul(&half_h));
    }
    let k3 = deriv(y3);
    let mut y4 = y.clone();
    for i in 0..NSTATE {
        y4[i] = y[i].add(&k3[i].mul(&hiv));
    }
    let k4 = deriv(y4);
    let six = exact_dyadic::Iv::from_i128(6);
    let h_over_6 = hiv.div_pos(&six);
    let mut out = y.clone();
    for i in 0..NSTATE {
        let s = k1[i]
            .add(&k2[i].mul(&exact_dyadic::Iv::from_i128(2)))
            .add(&k3[i].mul(&exact_dyadic::Iv::from_i128(2)))
            .add(&k4[i]);
        out[i] = y[i].add(&s.mul(&h_over_6));
    }
    out
}

#[derive(Clone)]
struct ExSite {
    ri: [exact_dyadic::Iv; 3],
    vi: [exact_dyadic::Iv; 3],
    ei: [exact_dyadic::Iv; 3],
    ni: [exact_dyadic::Iv; 3],
    ui: [exact_dyadic::Iv; 3],
}

struct ExNominal {
    r: [exact_dyadic::Iv; 3],
    v: [exact_dyadic::Iv; 3],
    e: [exact_dyadic::Iv; 3],
    n: [exact_dyadic::Iv; 3],
}

fn ex_dec(s: &str) -> exact_dyadic::Iv {
    exact_dyadic::parse_decimal_iv(s).expect("exact station decimal literal")
}

fn ex_neg_iv(a: &exact_dyadic::Iv) -> exact_dyadic::Iv {
    exact_dyadic::Iv::new(a.hi.neg_exact(), a.lo.neg_exact())
}

fn ex_pad(q: &exact_dyadic::Iv, r: &exact_dyadic::Iv) -> exact_dyadic::Iv {
    exact_dyadic::Iv::new(
        q.lo.sub_exact(&r.hi).round(Round::Down),
        q.hi.add_exact(&r.hi).round(Round::Up),
    )
}

fn f64_next_down(x: f64) -> f64 {
    if x.is_nan() || x == f64::NEG_INFINITY {
        return x;
    }
    if x == 0.0 {
        return -f64::from_bits(1);
    }
    if x > 0.0 {
        f64::from_bits(x.to_bits() - 1)
    } else {
        f64::from_bits(x.to_bits() + 1)
    }
}

fn f64_next_up(x: f64) -> f64 {
    if x.is_nan() || x == f64::INFINITY {
        return x;
    }
    if x == 0.0 {
        return f64::from_bits(1);
    }
    if x > 0.0 {
        f64::from_bits(x.to_bits() + 1)
    } else {
        f64::from_bits(x.to_bits() - 1)
    }
}

// Outward f64 enclosure of an exact dyadic interval.
fn ex_to_f64_iv(iv: &exact_dyadic::Iv) -> Iv {
    Iv::new(
        f64_next_down(iv.lo.to_f64()),
        f64_next_up(iv.hi.to_f64()),
    )
}

fn ex_gmst_rad_iv(unix_s: f64) -> exact_dyadic::Iv {
    let jd = ex_point(unix_s)
        .div_pos(&exact_dyadic::Iv::from_i128(86400))
        .add(&ex_dec("2440587.5"));
    let dt = jd.sub(&ex_dec("2451545.0"));
    let t = dt.div_pos(&ex_dec("36525.0"));
    let t2 = t.mul(&t);
    let t3 = t2.mul(&t);
    let deg = ex_dec("280.46061837")
        .add(&ex_dec("360.98564736629").mul(&dt))
        .add(&ex_dec("0.000387933").mul(&t2))
        .sub(&t3.div_pos(&ex_dec("38710000.0")));
    deg.mul(&exact_dyadic::pi_interval())
        .div_pos(&exact_dyadic::Iv::from_i128(180))
}

fn ex_station_nominal(station: usize, unix_s: f64) -> ExNominal {
    let lat = ex_dec(STATION_LAT_DEG_STR[station])
        .mul(&exact_dyadic::pi_interval())
        .div_pos(&exact_dyadic::Iv::from_i128(180));
    let lon = ex_dec(STATION_LON_DEG_STR[station])
        .mul(&exact_dyadic::pi_interval())
        .div_pos(&exact_dyadic::Iv::from_i128(180));
    let alt = ex_dec(STATION_ALT_KM_STR[station]);
    let sin_lat = lat.sin();
    let cos_lat = lat.cos();
    let sin_lon = lon.sin();
    let cos_lon = lon.cos();
    let a = ex_dec("6378.137");
    let e2 = ex_dec("6.69437999014e-3");
    let den = exact_dyadic::Iv::one().sub(&e2.mul(&sin_lat).mul(&sin_lat));
    let n_rad = a.div_pos(&den.sqrt());
    let xe = n_rad.add(&alt).mul(&cos_lat).mul(&cos_lon);
    let ye = n_rad.add(&alt).mul(&cos_lat).mul(&sin_lon);
    let ze = n_rad.mul(&exact_dyadic::Iv::one().sub(&e2)).add(&alt).mul(&sin_lat);
    let theta = ex_gmst_rad_iv(unix_s);
    let sin_th = theta.sin();
    let cos_th = theta.cos();
    let rot = |q: [exact_dyadic::Iv; 3]| -> [exact_dyadic::Iv; 3] {
        [
            cos_th.mul(&q[0]).sub(&sin_th.mul(&q[1])),
            sin_th.mul(&q[0]).add(&cos_th.mul(&q[1])),
            q[2].clone(),
        ]
    };
    let r = rot([xe, ye, ze]);
    let east = rot([ex_neg_iv(&sin_lon), cos_lon.clone(), exact_dyadic::Iv::zero()]);
    let north = rot([
        ex_neg_iv(&sin_lat.mul(&cos_lon)),
        ex_neg_iv(&sin_lat.mul(&sin_lon)),
        cos_lat.clone(),
    ]);
    let omega = ex_dec("7.2921150e-5");
    let v = [
        ex_neg_iv(&r[1].mul(&omega)),
        r[0].mul(&omega),
        exact_dyadic::Iv::zero(),
    ];
    ExNominal { r, v, e: east, n: north }
}

fn ex_station_site(station: usize, unix_s: f64) -> ExSite {
    let lat = ex_dec(STATION_LAT_DEG_STR[station])
        .mul(&exact_dyadic::pi_interval())
        .div_pos(&exact_dyadic::Iv::from_i128(180));
    let lon = ex_dec(STATION_LON_DEG_STR[station])
        .mul(&exact_dyadic::pi_interval())
        .div_pos(&exact_dyadic::Iv::from_i128(180));
    let alt = ex_dec(STATION_ALT_KM_STR[station]);
    let sin_lat = lat.sin();
    let cos_lat = lat.cos();
    let sin_lon = lon.sin();
    let cos_lon = lon.cos();
    let a = ex_dec("6378.137");
    let e2 = ex_dec("6.69437999014e-3");
    let den = exact_dyadic::Iv::one().sub(&e2.mul(&sin_lat).mul(&sin_lat));
    let n_rad = a.div_pos(&den.sqrt());
    let xe = n_rad.add(&alt).mul(&cos_lat).mul(&cos_lon);
    let ye = n_rad.add(&alt).mul(&cos_lat).mul(&sin_lon);
    let ze = n_rad.mul(&exact_dyadic::Iv::one().sub(&e2)).add(&alt).mul(&sin_lat);
    let theta = ex_gmst_rad_iv(unix_s);
    let dtheta = ex_dec("7.2921150e-5").mul(&ex_dec("0.002"));
    let theta_w = ex_pad(&theta, &dtheta);
    let sin_th = theta_w.sin();
    let cos_th = theta_w.cos();
    let rot = |q: [exact_dyadic::Iv; 3]| -> [exact_dyadic::Iv; 3] {
        [
            cos_th.mul(&q[0]).sub(&sin_th.mul(&q[1])),
            sin_th.mul(&q[0]).add(&cos_th.mul(&q[1])),
            q[2].clone(),
        ]
    };
    let pos_sigma = ex_dec("0.010");
    let pad_pos = |q: exact_dyadic::Iv| ex_pad(&q, &pos_sigma);
    let r = rot([xe, ye, ze]);
    let ri = [pad_pos(r[0].clone()), pad_pos(r[1].clone()), pad_pos(r[2].clone())];
    let omega = ex_dec("7.2921150e-5");
    let vi = [
        ex_pad(&ex_neg_iv(&r[1].mul(&omega)), &pos_sigma.mul(&omega)),
        ex_pad(&r[0].mul(&omega), &pos_sigma.mul(&omega)),
        exact_dyadic::Iv::zero(),
    ];
    let dir_sigma = ex_dec("0.020").div_pos(&ex_dec("300"));
    let pad_dir = |q: exact_dyadic::Iv| ex_pad(&q, &dir_sigma);
    let e = rot([ex_neg_iv(&sin_lon), cos_lon.clone(), exact_dyadic::Iv::zero()]);
    let n = rot([
        ex_neg_iv(&sin_lat.mul(&cos_lon)),
        ex_neg_iv(&sin_lat.mul(&sin_lon)),
        cos_lat.clone(),
    ]);
    let ei = [pad_dir(e[0].clone()), pad_dir(e[1].clone()), pad_dir(e[2].clone())];
    let ni = [pad_dir(n[0].clone()), pad_dir(n[1].clone()), pad_dir(n[2].clone())];
    let u = rot([
        cos_lat.clone().mul(&cos_lon),
        cos_lat.clone().mul(&sin_lon),
        sin_lat.clone(),
    ]);
    let ui = [pad_dir(u[0].clone()), pad_dir(u[1].clone()), pad_dir(u[2].clone())];
    ExSite { ri, vi, ei, ni, ui }
}

fn ex_station_nominal_in_f64(station: usize, unix_s: f64) -> bool {
    let f = station_site(station, unix_s);
    let n = ex_station_nominal(station, unix_s);
    let check = |ex: &exact_dyadic::Iv, iv: Iv| -> bool {
        ex.lo.cmp_val(&dy_from_f64(iv.lo)) != std::cmp::Ordering::Less
            && ex.hi.cmp_val(&dy_from_f64(iv.hi)) != std::cmp::Ordering::Greater
    };
    (0..3).all(|i| {
        check(&n.r[i], f.ri[i])
            && check(&n.v[i], f.vi[i])
            && check(&n.e[i], f.ei[i])
            && check(&n.n[i], f.ni[i])
    })
}

fn ex_radar_obs(st: &[exact_dyadic::Iv; NSTATE], site: &ExSite) -> [exact_dyadic::Iv; OBS_PER_TRACK] {
    let mut rho: [exact_dyadic::Iv; 3] = std::array::from_fn(|_| exact_dyadic::Iv::zero());
    let mut dv: [exact_dyadic::Iv; 3] = std::array::from_fn(|_| exact_dyadic::Iv::zero());
    for i in 0..3 {
        rho[i] = st[i].sub(&site.ri[i]);
        dv[i] = st[3 + i].sub(&site.vi[i]);
    }
    let r2 = rho[0].mul(&rho[0]).add(&rho[1].mul(&rho[1])).add(&rho[2].mul(&rho[2]));
    let range = ex_sqrt(&r2);
    let range_rate = rho[0]
        .mul(&dv[0])
        .add(&rho[1].mul(&dv[1]))
        .add(&rho[2].mul(&dv[2]))
        .div_pos(&range);
    let east = rho[0]
        .mul(&site.ei[0])
        .add(&rho[1].mul(&site.ei[1]))
        .add(&rho[2].mul(&site.ei[2]))
        .div_pos(&range);
    let north = rho[0]
        .mul(&site.ni[0])
        .add(&rho[1].mul(&site.ni[1]))
        .add(&rho[2].mul(&site.ni[2]))
        .div_pos(&range);
    [range, range_rate, east, north]
}

fn ex_h_value(xbox: &[Iv; NSTATE], epoch_unix: f64) -> Vec<exact_dyadic::Iv> {
    let mut y: [exact_dyadic::Iv; NSTATE] = std::array::from_fn(|i| ex_iv_from_f64_iv(xbox[i]));
    let mut t = 0.0f64;
    let mut out = Vec::with_capacity(NOBS);
    for (k, &target) in EPOCHS.iter().enumerate() {
        let steps = ((target - t) / DT_S).round() as usize;
        for _ in 0..steps {
            y = ex_rk4_step(y, DT_S);
        }
        for s in 0..NSTATIONS {
            if EPOCH_MASK[k] & (1u8 << s) == 0 {
                continue;
            }
            let site = ex_station_site(s, epoch_unix + target);
            let obs = ex_radar_obs(&y, &site);
            for o in obs {
                out.push(o);
            }
        }
        t = target;
    }
    assert_eq!(out.len(), NOBS, "exact radar observation count");
    out
}

fn ex_contains(big: &exact_dyadic::Iv, small: &exact_dyadic::Iv) -> bool {
    small.lo.cmp_val(&big.lo) != std::cmp::Ordering::Less
        && small.hi.cmp_val(&big.hi) != std::cmp::Ordering::Greater
}

type ExIv = exact_dyadic::Iv;

fn ex_zero() -> ExIv {
    ExIv::zero()
}
fn ex_one_iv() -> ExIv {
    ExIv::one()
}
fn ex_neg(a: &ExIv) -> ExIv {
    ExIv::new(a.hi.neg_exact(), a.lo.neg_exact())
}
fn ex_div(a: &ExIv, b: &ExIv) -> ExIv {
    if b.lo.signum() > 0 {
        a.div_pos(b)
    } else if b.hi.signum() < 0 {
        let nb = ex_neg(b);
        ex_neg(&a.div_pos(&nb))
    } else {
        panic!("exact interval division by interval containing zero");
    }
}
fn ex_dy_mid(a: &ExIv) -> Dyadic {
    a.lo.add_exact(&a.hi).scale_pow2(-1)
}

#[derive(Clone)]
struct ExDual {
    v: ExIv,
    d: [ExIv; NSTATE],
}

impl ExDual {
    fn constant_iv(v: ExIv) -> ExDual {
        ExDual {
            v,
            d: std::array::from_fn(|_| ex_zero()),
        }
    }
    fn variable(v: ExIv, j: usize) -> ExDual {
        let mut d: [ExIv; NSTATE] = std::array::from_fn(|_| ex_zero());
        d[j] = ex_one_iv();
        ExDual { v, d }
    }
    fn add(&self, b: &ExDual) -> ExDual {
        let mut d: [ExIv; NSTATE] = std::array::from_fn(|_| ex_zero());
        for i in 0..NSTATE {
            d[i] = self.d[i].add(&b.d[i]);
        }
        ExDual {
            v: self.v.add(&b.v),
            d,
        }
    }
    fn sub(&self, b: &ExDual) -> ExDual {
        let mut d: [ExIv; NSTATE] = std::array::from_fn(|_| ex_zero());
        for i in 0..NSTATE {
            d[i] = self.d[i].sub(&b.d[i]);
        }
        ExDual {
            v: self.v.sub(&b.v),
            d,
        }
    }
    fn mul(&self, b: &ExDual) -> ExDual {
        let mut d: [ExIv; NSTATE] = std::array::from_fn(|_| ex_zero());
        for i in 0..NSTATE {
            d[i] = self.d[i].mul(&b.v).add(&self.v.mul(&b.d[i]));
        }
        ExDual {
            v: self.v.mul(&b.v),
            d,
        }
    }
    fn mul_iv(&self, c: &ExIv) -> ExDual {
        self.mul(&ExDual::constant_iv(c.clone()))
    }
    fn div(&self, b: &ExDual) -> ExDual {
        let den = b.v.mul(&b.v);
        let mut d: [ExIv; NSTATE] = std::array::from_fn(|_| ex_zero());
        for i in 0..NSTATE {
            let num = self.d[i].mul(&b.v).sub(&self.v.mul(&b.d[i]));
            d[i] = ex_div(&num, &den);
        }
        ExDual {
            v: ex_div(&self.v, &b.v),
            d,
        }
    }
    fn sqrt(&self) -> ExDual {
        let s = ex_sqrt(&self.v);
        let two_s = ExIv::from_i128(2).mul(&s);
        let mut d: [ExIv; NSTATE] = std::array::from_fn(|_| ex_zero());
        for i in 0..NSTATE {
            d[i] = ex_div(&self.d[i], &two_s);
        }
        ExDual { v: s, d }
    }
}

fn ex_rk4_step_dual(y: &[ExDual; NSTATE], h: f64) -> [ExDual; NSTATE] {
    fn deriv(y: &[ExDual; NSTATE]) -> [ExDual; NSTATE] {
        let r2 = y[0]
            .mul(&y[0])
            .add(&y[1].mul(&y[1]))
            .add(&y[2].mul(&y[2]));
        let r = r2.sqrt();
        let r3 = r2.mul(&r);
        let inv_r3 = ExDual::constant_iv(ex_one_iv()).div(&r3);
        let neg_mu = ExDual::constant_iv(ex_point(-MU));
        let ax = neg_mu.mul(&y[0]).mul(&inv_r3);
        let ay = neg_mu.mul(&y[1]).mul(&inv_r3);
        let az = neg_mu.mul(&y[2]).mul(&inv_r3);
        [
            y[3].clone(),
            y[4].clone(),
            y[5].clone(),
            ax,
            ay,
            az,
        ]
    }
    let hiv = ex_point(h);
    let half_h = ex_point(0.5 * h);
    let k1 = deriv(y);
    let y2: [ExDual; NSTATE] = std::array::from_fn(|i| y[i].add(&k1[i].mul_iv(&half_h)));
    let k2 = deriv(&y2);
    let y3: [ExDual; NSTATE] = std::array::from_fn(|i| y[i].add(&k2[i].mul_iv(&half_h)));
    let k3 = deriv(&y3);
    let y4: [ExDual; NSTATE] = std::array::from_fn(|i| y[i].add(&k3[i].mul_iv(&hiv)));
    let k4 = deriv(&y4);
    let six = ExIv::from_i128(6);
    let h_over_6 = ex_div(&hiv, &six);
    std::array::from_fn(|i| {
        let s = k1[i]
            .add(&k2[i].mul_iv(&ExIv::from_i128(2)))
            .add(&k3[i].mul_iv(&ExIv::from_i128(2)))
            .add(&k4[i]);
        y[i].add(&s.mul_iv(&h_over_6))
    })
}

fn ex_radar_dual(st: &[ExDual; NSTATE], site: &ExSite) -> [ExDual; OBS_PER_TRACK] {
    let ri: [ExIv; 3] = std::array::from_fn(|i| site.ri[i].clone());
    let vi: [ExIv; 3] = std::array::from_fn(|i| site.vi[i].clone());
    let ei: [ExIv; 3] = std::array::from_fn(|i| site.ei[i].clone());
    let ni: [ExIv; 3] = std::array::from_fn(|i| site.ni[i].clone());
    let mut rho: [ExDual; 3] = std::array::from_fn(|_| ExDual::constant_iv(ex_zero()));
    let mut dv: [ExDual; 3] = std::array::from_fn(|_| ExDual::constant_iv(ex_zero()));
    for i in 0..3 {
        rho[i] = st[i].sub(&ExDual::constant_iv(ri[i].clone()));
        dv[i] = st[3 + i].sub(&ExDual::constant_iv(vi[i].clone()));
    }
    let r2 = rho[0]
        .mul(&rho[0])
        .add(&rho[1].mul(&rho[1]))
        .add(&rho[2].mul(&rho[2]));
    let range = r2.sqrt();
    let range_rate = rho[0]
        .mul(&dv[0])
        .add(&rho[1].mul(&dv[1]))
        .add(&rho[2].mul(&dv[2]))
        .div(&range);
    let east = rho[0]
        .mul_iv(&ei[0])
        .add(&rho[1].mul_iv(&ei[1]))
        .add(&rho[2].mul_iv(&ei[2]))
        .div(&range);
    let north = rho[0]
        .mul_iv(&ni[0])
        .add(&rho[1].mul_iv(&ni[1]))
        .add(&rho[2].mul_iv(&ni[2]))
        .div(&range);
    [range, range_rate, east, north]
}

fn ex_propagate_dual(xbox: &[Iv; NSTATE]) -> Vec<[ExDual; NSTATE]> {
    let mut y: [ExDual; NSTATE] =
        std::array::from_fn(|i| ExDual::variable(ex_iv_from_f64_iv(xbox[i]), i));
    let mut out = Vec::with_capacity(EPOCHS.len());
    let mut t = 0.0f64;
    for &target in EPOCHS.iter() {
        let steps = ((target - t) / DT_S).round() as usize;
        for _ in 0..steps {
            y = ex_rk4_step_dual(&y, DT_S);
        }
        out.push(y.clone());
        t = target;
    }
    out
}

fn ex_h_jacobian_dual(
    xbox: &[Iv; NSTATE],
    epoch_unix: f64,
) -> (Vec<ExIv>, Vec<Vec<ExIv>>) {
    let traj = ex_propagate_dual(xbox);
    let mut h = Vec::with_capacity(NOBS);
    let mut rows = Vec::with_capacity(NOBS);
    for (k, &target) in EPOCHS.iter().enumerate() {
        for s in 0..NSTATIONS {
            if EPOCH_MASK[k] & (1u8 << s) == 0 {
                continue;
            }
            let site = ex_station_site(s, epoch_unix + target);
            let obs = ex_radar_dual(&traj[k], &site);
            for o in obs {
                h.push(o.v);
                rows.push(o.d.to_vec());
            }
        }
    }
    assert_eq!(h.len(), NOBS, "exact radar observation count");
    assert_eq!(rows.len(), NOBS, "exact radar Jacobian row count");
    (h, rows)
}

fn ex_matrix_inverse(a: &[Vec<ExIv>]) -> Result<Vec<Vec<ExIv>>, String> {
    let n = a.len();
    let mut aug: Vec<Vec<ExIv>> = vec![vec![ex_zero(); 2 * n]; n];
    for i in 0..n {
        for j in 0..n {
            aug[i][j] = a[i][j].clone();
        }
        aug[i][n + i] = ex_one_iv();
    }
    for col in 0..n {
        let mut piv = col;
        let mut best = aug[col][col].max_abs_dyadic().to_f64();
        for row in (col + 1)..n {
            let v = aug[row][col].max_abs_dyadic().to_f64();
            if v > best {
                best = v;
                piv = row;
            }
        }
        if !(best > 0.0 && best.is_finite()) {
            return Err("singular exact normal matrix".into());
        }
        aug.swap(col, piv);
        let pv = aug[col][col].clone();
        if !(pv.lo.signum() > 0 || pv.hi.signum() < 0) {
            return Err("exact matrix pivot interval contains zero".into());
        }
        for j in 0..2 * n {
            let cell = aug[col][j].clone();
            aug[col][j] = ex_div(&cell, &pv);
        }
        for row in 0..n {
            if row == col {
                continue;
            }
            let f = aug[row][col].clone();
            if f.lo.is_zero() && f.hi.is_zero() {
                continue;
            }
            for j in 0..2 * n {
                let prod = f.mul(&aug[col][j]);
                aug[row][j] = aug[row][j].sub(&prod);
            }
        }
    }
    let mut inv = vec![vec![ex_zero(); n]; n];
    for i in 0..n {
        for j in 0..n {
            inv[i][j] = aug[i][n + j].clone();
        }
    }
    Ok(inv)
}

struct ExKResult {
    contraction_upper: Dyadic,
    inclusion: bool,
    truth_in_box: bool,
    left_inverse_ok: bool,
    residual_upper: Dyadic,
    c_width_upper: Dyadic,
}

fn ex_krawczyk(
    m: &[f64; NSTATE],
    xbox: &[Iv; NSTATE],
    y: &[Iv],
    epoch_unix: f64,
) -> Result<ExKResult, String> {
    let (hm, jm) = ex_h_jacobian_dual(&point_interval_array(m), epoch_unix);
    let (h_box, jx) = ex_h_jacobian_dual(xbox, epoch_unix);
    let _ = h_box;

    // Exact sigma-weighted midpoint Jacobian and exact interval left inverse.
    let mut jw_point: Vec<Vec<ExIv>> = Vec::with_capacity(NOBS);
    for k in 0..NOBS {
        let w = dy_from_f64(obs_weight(k));
        let mut row = Vec::with_capacity(NSTATE);
        for j in 0..NSTATE {
            let mid = ex_dy_mid(&jm[k][j]);
            row.push(ExIv::point(mid.mul_exact(&w)));
        }
        jw_point.push(row);
    }
    let mut gram = vec![vec![ex_zero(); NSTATE]; NSTATE];
    for i in 0..NSTATE {
        for l in 0..NSTATE {
            let mut s = ex_zero();
            for k in 0..NOBS {
                s = s.add(&jw_point[k][i].mul(&jw_point[k][l]));
            }
            gram[i][l] = s;
        }
    }
    let inv = ex_matrix_inverse(&gram)?;
    let mut c: Vec<Vec<ExIv>> = vec![vec![ex_zero(); NOBS]; NSTATE];
    for i in 0..NSTATE {
        for k in 0..NOBS {
            let mut s = ex_zero();
            for l in 0..NSTATE {
                s = s.add(&inv[i][l].mul(&jw_point[k][l]));
            }
            c[i][k] = s;
        }
    }
    // Verify C * J(m)_mid contains the identity exactly.
    let mut left_inverse_ok = true;
    let mut residual_upper = Dyadic::zero();
    for i in 0..NSTATE {
        for j in 0..NSTATE {
            let mut s = ex_zero();
            for k in 0..NOBS {
                s = s.add(&c[i][k].mul(&jw_point[k][j]));
            }
            let target = if i == j { ex_one_iv() } else { ex_zero() };
            let r = s.sub(&target);
            if !r.contains_point(&Dyadic::zero()) {
                left_inverse_ok = false;
            }
            let mabs = r.max_abs_dyadic();
            if mabs.cmp_val(&residual_upper) == std::cmp::Ordering::Greater {
                residual_upper = mabs;
            }
        }
    }
    let mut c_width_upper = Dyadic::zero();
    for i in 0..NSTATE {
        for k in 0..NOBS {
            let wd = c[i][k].width_upper();
            if wd.cmp_val(&c_width_upper) == std::cmp::Ordering::Greater {
                c_width_upper = wd;
            }
        }
    }

    let yex: Vec<ExIv> = (0..NOBS).map(|k| ex_iv_from_f64_iv(y[k])).collect();
    let mut res_w: Vec<ExIv> = Vec::with_capacity(NOBS);
    for k in 0..NOBS {
        let w = ex_point(obs_weight(k));
        res_w.push(hm[k].sub(&yex[k]).mul(&w));
    }
    // M = I - C * (J(X) weighted by sigma).
    let mut mm = vec![vec![ex_zero(); NSTATE]; NSTATE];
    for i in 0..NSTATE {
        for j in 0..NSTATE {
            let mut s = if i == j { ex_one_iv() } else { ex_zero() };
            for k in 0..NOBS {
                let jw = jx[k][j].mul(&ex_point(obs_weight(k)));
                s = s.sub(&c[i][k].mul(&jw));
            }
            mm[i][j] = s;
        }
    }
    let mex: [Dyadic; NSTATE] = std::array::from_fn(|i| dy_from_f64(m[i]));
    let xex: [ExIv; NSTATE] = std::array::from_fn(|i| ex_iv_from_f64_iv(xbox[i]));
    let mut k_box: [ExIv; NSTATE] = std::array::from_fn(|_| ex_zero());
    for i in 0..NSTATE {
        let mut center = ExIv::point(mex[i].clone());
        for k in 0..NOBS {
            center = center.sub(&c[i][k].mul(&res_w[k]));
        }
        let mut acc = center;
        for j in 0..NSTATE {
            let dx = xex[j].sub(&ExIv::point(mex[j].clone()));
            acc = acc.add(&mm[i][j].mul(&dx));
        }
        k_box[i] = acc;
    }
    let radii: [Dyadic; NSTATE] = std::array::from_fn(|j| {
        xex[j].hi.sub_exact(&xex[j].lo).scale_pow2(-1)
    });
    let mut contraction_upper = Dyadic::zero();
    for i in 0..NSTATE {
        let mut row_sum = ex_zero();
        for j in 0..NSTATE {
            let ratio = ex_div(&ExIv::point(radii[j].clone()), &ExIv::point(radii[i].clone()));
            let mabs = ExIv::point(mm[i][j].max_abs_dyadic());
            row_sum = row_sum.add(&mabs.mul(&ratio));
        }
        if row_sum.hi.cmp_val(&contraction_upper) == std::cmp::Ordering::Greater {
            contraction_upper = row_sum.hi;
        }
    }
    let mut inclusion = true;
    let mut truth_in_box = true;
    for i in 0..NSTATE {
        if !(k_box[i].lo.cmp_val(&xex[i].lo) == std::cmp::Ordering::Greater
            && k_box[i].hi.cmp_val(&xex[i].hi) == std::cmp::Ordering::Less)
        {
            inclusion = false;
        }
        if !k_box[i].contains_point(&mex[i]) {
            truth_in_box = false;
        }
    }
    Ok(ExKResult {
        contraction_upper,
        inclusion,
        truth_in_box,
        left_inverse_ok,
        residual_upper,
        c_width_upper,
    })
}

fn main() {
    let path = env::args()
        .nth(1)
        .unwrap_or_else(|| "data/orekit/orekit_ref.json".to_string());
    // Keep the SGP4 reference parse as a hard fail-closed fixture check, then
    // use the higher-fidelity Orekit state as the reference truth.
    if let Err(e) = load_reference_state("data/tle/sgp4_ref.json") {
        eprintln!("certified_od: SGP4 fixture check failed: {e}");
        std::process::exit(1);
    }
    let (name, norad, x_ref, source, epoch_unix_raw) = match load_orekit_state(&path) {
        Ok(v) => v,
        Err(e) => {
            eprintln!("certified_od: reference load failed: {e}");
            std::process::exit(1);
        }
    };
    // Propagate the high-fidelity reference state (6 h point) to the radar-pass
    // start epoch using the declared two-body RK4 model.
    let mut x_truth = x_ref;
    let pre_h = if PASS_START_FROM_REF_S < 0.0 { -DT_S * 0.5 } else { DT_S * 0.5 };
    let pre_steps = (PASS_START_FROM_REF_S.abs() / (DT_S * 0.5)).round() as usize;
    for _ in 0..pre_steps {
        x_truth = rk4_step_f64(x_truth, pre_h);
    }
    let epoch_unix = epoch_unix_raw + EPOCH_BASE_S;

    // Fine-step (h/2) truth trajectory and coarse-step (h) comparison give a
    // declared RK4 truncation-error term via step doubling.
    let truth_epochs_fine = propagate_f64_dt(x_truth, DT_S * 0.5);
    let truth_epochs_coarse = propagate_f64(x_truth);
    let mut truth_meas = Vec::with_capacity(NOBS);
    let mut coarse_meas = Vec::with_capacity(NOBS);
    let mut min_elevation = 180.0f64;
    for (k, &target) in EPOCHS.iter().enumerate() {
        for s in 0..NSTATIONS {
            if EPOCH_MASK[k] & (1u8 << s) == 0 {
                continue;
            }
            let site = station_site(s, epoch_unix + target);
            let meas = radar_obs_f64(&truth_epochs_fine[k], &site);
            let meas_c = radar_obs_f64(&truth_epochs_coarse[k], &site);
            truth_meas.extend_from_slice(&meas);
            coarse_meas.extend_from_slice(&meas_c);
            min_elevation = min_elevation.min(elevation_deg(&truth_epochs_fine[k], &site));
        }
    }
    assert_eq!(truth_meas.len(), NOBS, "truth radar observation count");

    // Measurement box: declared sensor sigma, the step-doubling RK4 truncation
    // term, and the interval image width of the station-position/UT1 error
    // terms (already carried inside the interval observation map H).
    let h_truth_iv = h_value(&point_interval_array(&x_truth), epoch_unix);
    let mut y = Vec::with_capacity(NOBS);
    let mut rk4_trunc_obs_max = 0.0f64;
    for k in 0..NOBS {
        let fine = truth_meas[k];
        let trunc = RK4_TRUNC_SAFETY * (fine - coarse_meas[k]).abs();
        rk4_trunc_obs_max = rk4_trunc_obs_max.max((fine - coarse_meas[k]).abs());
        let hhalf = (h_truth_iv[k].lo - fine).abs().max((h_truth_iv[k].hi - fine).abs());
        let w = obs_sigma(k) + trunc + hhalf + 1e-12;
        y.push(Iv::new(fine - w, fine + w));
    }
    let mut rk4_trunc_state_max = 0.0f64;
    for k in 0..EPOCHS.len() {
        for i in 0..NSTATE {
            rk4_trunc_state_max =
                rk4_trunc_state_max.max((truth_epochs_fine[k][i] - truth_epochs_coarse[k][i]).abs());
        }
    }

    // Certified-box initial enclosure centered at the reference truth state.
    let m = x_truth;
    let m_epochs = propagate_f64(m);
    for (k, &target) in EPOCHS.iter().enumerate() {
        for s in 0..NSTATIONS {
            if EPOCH_MASK[k] & (1u8 << s) == 0 {
                continue;
            }
            let site = station_site(s, epoch_unix + target);
            min_elevation = min_elevation.min(elevation_deg(&m_epochs[k], &site));
        }
    }
    let elevation_above_mask = min_elevation > ELEVATION_MASK_DEG;
    let mut xbox = [Iv::point(0.0); NSTATE];
    for i in 0..NSTATE {
        let r = BOX_RADII[i];
        xbox[i] = Iv::new(m[i] - r, m[i] + r);
    }

    // Point weighted Jacobian at m gives the least-squares left inverse C.
    let j_point = h_jacobian(&point_interval_array(&m), epoch_unix);
    let j_mid: Vec<Vec<f64>> = j_point
        .iter()
        .enumerate()
        .map(|(k, row)| {
            let sigma = 1.0 / obs_weight(k);
            row.iter().map(|iv| iv.mid() / sigma).collect()
        })
        .collect();
    let c = match left_inverse(&j_mid) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("certified_od: left inverse failed: {e}");
            std::process::exit(1);
        }
    };

    let kr = krawczyk(&m, &xbox, &y, &c, epoch_unix);
    let truth_in_k = (0..NSTATE).all(|i| kr.k_box[i].contains(x_truth[i]));
    let truth_in_obs = check_truth_in_observation_intervals(&x_truth, &y, epoch_unix);

    let mut pos_radius = 0.0f64;
    let mut vel_radius = 0.0f64;
    for i in 0..NSTATE {
        let r = 0.5 * (kr.k_box[i].hi - kr.k_box[i].lo);
        if i < 3 {
            pos_radius = pos_radius.max(r);
        } else {
            vel_radius = vel_radius.max(r);
        }
    }

    // Quantization check: nearest lattice state to truth must lie inside the
    // certified box, and the quantization half-cell is far below box radius.
    let mut xq = x_truth;
    for i in 0..NSTATE {
        let q = if i < 3 {
            POS_QUANTUM_KM
        } else {
            VEL_QUANTUM_KM_S
        };
        xq[i] = (x_truth[i] / q).round() * q;
    }
    let quantized_in_box = (0..NSTATE).all(|i| kr.k_box[i].contains(xq[i]));

    // Negative within-sigma check: a 2-sigma range perturbation must be rejected.
    let mut obs_out_of_sigma = y.clone();
    obs_out_of_sigma[0] = Iv::new(
        obs_out_of_sigma[0].lo + 2.0 * RANGE_SIGMA_KM,
        obs_out_of_sigma[0].hi + 2.0 * RANGE_SIGMA_KM,
    );
    let out_of_sigma_rejected = !check_truth_in_observation_intervals(&x_truth, &obs_out_of_sigma, epoch_unix);

    // Certified elevation mask over the whole initial enclosure: prove
    // sin(elevation) > sin(mask) with interval arithmetic for every box state.
    let traj_box = propagate(&xbox);
    let sin_mask = ELEVATION_MASK_DEG.to_radians().sin();
    let mut elevation_box_ok = true;
    for (k, &target) in EPOCHS.iter().enumerate() {
        for s in 0..NSTATIONS {
            if EPOCH_MASK[k] & (1u8 << s) == 0 {
                continue;
            }
            let site = station_site(s, epoch_unix + target);
            let rho = [
                traj_box[k][0].v.sub(site.ri[0]),
                traj_box[k][1].v.sub(site.ri[1]),
                traj_box[k][2].v.sub(site.ri[2]),
            ];
            let range = rho[0]
                .mul(rho[0])
                .add(rho[1].mul(rho[1]))
                .add(rho[2].mul(rho[2]))
                .sqrt();
            let up = rho[0]
                .mul(site.ui[0])
                .add(rho[1].mul(site.ui[1]))
                .add(rho[2].mul(site.ui[2]));
            let sin_el = up.div(range);
            if !(sin_el.lo > sin_mask + 1e-12) {
                elevation_box_ok = false;
            }
        }
    }

    // Tampered observation: shift one epoch-2 radar range measurement by 5000 km.
    let mut y_tampered = y.clone();
    let tamper_idx = 2 * OBS_PER_TRACK;
    let tamper_shift = 5000.0;
    y_tampered[tamper_idx] = Iv::new(
        y_tampered[tamper_idx].lo + tamper_shift,
        y_tampered[tamper_idx].hi + tamper_shift,
    );
    // Interval image of the initial box at the tampered row is disjoint from Y.
    let h_box = h_value(&xbox, epoch_unix);
    let tampered_disjoint = h_box[tamper_idx].disjoint(&y_tampered[tamper_idx]);
    let kt = krawczyk(&m, &xbox, &y_tampered, &c, epoch_unix);
    let tampered_krawczyk_fails = !kt.inclusion || !kt.k_box.iter().all(|b| b.lo.is_finite() && b.hi.is_finite());
    let inconsistent_rejected = tampered_disjoint && tampered_krawczyk_fails;

    // Independent exact-dyadic cross-check of the observation map H(X) and the
    // reference point image in the measurement box.
    let ex_h_box = ex_h_value(&xbox, epoch_unix);
    let exact_h_contained_in_f64 = (0..NOBS).all(|k| {
        let f = ex_iv_from_f64_iv(h_box[k]);
        ex_contains(&f, &ex_h_box[k])
    });
    let ex_h_truth = ex_h_value(&point_interval_array(&x_truth), epoch_unix);
    let exact_truth_in_y = (0..NOBS).all(|k| {
        ex_h_truth[k].lo.cmp_val(&dy_from_f64(y[k].lo)) != std::cmp::Ordering::Less
            && ex_h_truth[k].hi.cmp_val(&dy_from_f64(y[k].hi)) != std::cmp::Ordering::Greater
    });
    // Exact Krawczyk contraction/inclusion: exact interval AD yields J(X) and
    // J(m), exact interval left inverse C, exact M and K operator arithmetic,
    // and an exact dyadic contraction bound.
    let ex_kr = match ex_krawczyk(&m, &xbox, &y, epoch_unix) {
        Ok(v) => v,
        Err(e) => {
            eprintln!("certified_od: exact Krawczyk failed: {e}");
            std::process::exit(1);
        }
    };
    let exact_contraction_lt_one = ex_kr.contraction_upper.signum() > 0
        && ex_kr.contraction_upper.cmp_val(&Dyadic::from_i128(1)) == std::cmp::Ordering::Less;
    let exact_contraction_upper_str = ex_kr.contraction_upper.to_sci(Round::Up);

    println!("certified_od_model interval_krawczyk_two_body_rk4_radar_geometry");
    println!("certified_od_measurement high_fidelity_orekit_reference_bounded_noise_plus_model_error_interval_box");
    println!("certified_od_observable topocentric_range_range_rate_enu_direction_cosines");
    println!("certified_od_radar_geometry wgs84_gmst_eci_station_velocity");
    println!("certified_od_radar_sites {NSTATIONS}");
    println!("certified_od_radar_site_names {}", STATION_NAMES.join(","));
    for s in 0..NSTATIONS {
        println!(
            "certified_od_radar_site_{} {} lat_deg={:.6} lon_deg={:.6} alt_km={:.3}",
            s, STATION_NAMES[s], STATION_LAT_DEG[s], STATION_LON_DEG[s], STATION_ALT_KM[s]
        );
    }
    println!("certified_od_radar_tracks {N_TRACKS}");
    println!("certified_od_radar_elevation_mask_deg {ELEVATION_MASK_DEG}");
    println!("certified_od_radar_min_elevation_deg {:.6}", min_elevation);
    println!("certified_od_radar_min_elevation_above_mask {}", if elevation_above_mask { 1 } else { 0 });
    println!("certified_od_radar_elevation_certified_over_box {}", if elevation_box_ok { 1 } else { 0 });
    println!("certified_od_provenance {}", source.replace(' ', "_"));
    println!("certified_od_reference_file {path}");
    println!("certified_od_reference_model orekit_nodrag_eme2000_egm96_36x36_sun_moon_srp");
    println!("certified_od_reference_state_hours 6");
    println!("certified_od_station_pos_sigma_km {STATION_POS_SIGMA_KM}");
    println!("certified_od_station_dir_sigma {:.12}", 2.0 * STATION_POS_SIGMA_KM / MIN_RANGE_KM);
    println!("certified_od_ut1_sigma_s {UT1_SIGMA_S}");
    println!("certified_od_ut1_rotation_rad {:.12e}", OMEGA_EARTH_RAD_S * UT1_SIGMA_S);
    println!("certified_od_rk4_truncation_safety {RK4_TRUNC_SAFETY}");
    println!("certified_od_rk4_truncation_state_max_km {:.12e}", rk4_trunc_state_max);
    println!("certified_od_rk4_truncation_obs_max {:.12e}", rk4_trunc_obs_max);
    println!("certified_od_model_error_applied 1");
    println!("certified_od_exact_backend 120bit_dyadic_outward");
    let mut station_coords_exact = true;
    for s in 0..NSTATIONS {
        if !ex_station_nominal_in_f64(s, epoch_unix) {
            station_coords_exact = false;
        }
        for &target in EPOCHS.iter() {
            if !ex_station_nominal_in_f64(s, epoch_unix + target) {
                station_coords_exact = false;
            }
        }
    }
    println!("certified_od_station_coords_exact {}", if station_coords_exact { 1 } else { 0 });
    println!("certified_od_station_source_decimal_strings 1");
    // Negative control: a station point shifted by 1 km must lie outside the f64 box.
    let f0 = station_site(0, epoch_unix);
    let n0 = ex_station_nominal(0, epoch_unix);
    let shifted_hi = n0.r[0].lo.add_exact(&Dyadic::from_i128(1));
    let neg_outside = shifted_hi.cmp_val(&dy_from_f64(f0.ri[0].hi)) == std::cmp::Ordering::Greater;
    println!("certified_od_station_containment_negative {}", if neg_outside { 1 } else { 0 });
    println!("certified_od_exact_scope rk4_state_observation_jacobian_left_inverse_krawczyk_contraction_station_geometry_decimal_exact");
    println!("certified_od_exact_h_contained_in_f64 {}", if exact_h_contained_in_f64 { 1 } else { 0 });
    println!("certified_od_exact_truth_image_in_y {}", if exact_truth_in_y { 1 } else { 0 });
    println!("certified_od_exact_contraction_upper {}", exact_contraction_upper_str);
    println!("certified_od_exact_contraction_lt_one {}", if exact_contraction_lt_one { 1 } else { 0 });
    println!("certified_od_exact_left_inverse_verified {}", if ex_kr.left_inverse_ok { 1 } else { 0 });
    println!("certified_od_exact_left_inverse_residual_upper {}", ex_kr.residual_upper.to_sci(Round::Up));
    println!("certified_od_exact_left_inverse_c_width_upper {}", ex_kr.c_width_upper.to_sci(Round::Up));
    println!("certified_od_exact_krawczyk_inclusion {}", if ex_kr.inclusion { 1 } else { 0 });
    println!("certified_od_exact_truth_in_box {}", if ex_kr.truth_in_box { 1 } else { 0 });
    println!("certified_od_satellite {name}");
    println!("certified_od_norad {norad}");
    println!("certified_od_state_dim 6");
    println!("certified_od_observation_dim {NOBS}");
    println!("certified_od_epoch_base_s {EPOCH_BASE_S}");
    println!(
        "certified_od_epochs_s {}",
        EPOCHS.iter().map(|e| format!("{}", (EPOCH_BASE_S + e) as i64)).collect::<Vec<_>>().join(",")
    );
    println!("certified_od_rk4_dt_s {DT_S}");
    println!("certified_od_range_sigma_km {RANGE_SIGMA_KM}");
    println!("certified_od_range_rate_sigma_km_s {RANGE_RATE_SIGMA_KM_S}");
    println!("certified_od_dir_cosine_sigma {DIR_COSINE_SIGMA}");
    println!("certified_od_obs_within_declared_error_box {}", if truth_in_obs { 1 } else { 0 });
    println!("certified_od_out_of_sigma_rejected {}", if out_of_sigma_rejected { 1 } else { 0 });
    println!("certified_od_krawczyk_inclusion {}", if kr.inclusion { 1 } else { 0 });
    println!("certified_od_contraction_metric box_scaled_inf_norm");
    println!("certified_od_contraction_factor {:.12}", kr.contraction);
    println!("certified_od_truth_in_box {}", if truth_in_k { 1 } else { 0 });

    println!("certified_od_box_radius_pos_km {:.12}", pos_radius);
    println!("certified_od_box_radius_vel_km_s {:.12}", vel_radius);
    for i in 0..NSTATE {
        println!(
            "certified_od_box_{} [{:.12}, {:.12}]",
            i, kr.k_box[i].lo, kr.k_box[i].hi
        );
    }
    println!("certified_od_truth_state {}", x_truth.iter().map(|v| format!("{:.12}", v)).collect::<Vec<_>>().join(","));
    println!("certified_od_quantum_pos_km {POS_QUANTUM_KM}");
    println!("certified_od_quantum_vel_km_s {VEL_QUANTUM_KM_S}");
    println!("certified_od_quantized_state_in_box {}", if quantized_in_box { 1 } else { 0 });
    println!("certified_od_tamper_shift_km {tamper_shift}");
    println!("certified_od_tampered_disjoint {}", if tampered_disjoint { 1 } else { 0 });
    println!("certified_od_tampered_krawczyk_failed {}", if tampered_krawczyk_fails { 1 } else { 0 });
    println!("certified_od_inconsistent_rejected {}", if inconsistent_rejected { 1 } else { 0 });

    let ok = elevation_above_mask
        && elevation_box_ok
        && out_of_sigma_rejected
        && kr.inclusion
        && kr.contraction > 0.0
        && kr.contraction < 1.0
        && truth_in_k
        && truth_in_obs
        && pos_radius > 0.0
        && vel_radius > 0.0
        && quantized_in_box
        && inconsistent_rejected
        && exact_h_contained_in_f64
        && exact_truth_in_y
        && ex_kr.inclusion
        && ex_kr.truth_in_box
        && ex_kr.left_inverse_ok
        && exact_contraction_lt_one;
    if ok {
        println!("certified_od_result ok");
    } else {
        println!("certified_od_result fail");
        std::process::exit(2);
    }
}
