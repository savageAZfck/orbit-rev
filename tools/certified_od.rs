// certified_od.rs - pure Rust std certified orbit-determination box using real radar geometry.
//
// Model: nonlinear two-body Cartesian dynamics integrated with fixed-step RK4
// (dt = 5 s) as an exact real map x(t).  Observations are topocentric radar
// range, range-rate, and east/north line-of-sight direction cosines (equivalent
// to azimuth/elevation) from three real ground sites (Eglin AN/FPS-85,
// Haystack Observatory, NASA Wallops) during the ISS pass at 11820-12090 s
// after the TLE epoch.  Station ECI position and Earth-rotation velocity come
// from WGS84 geodetic coordinates and GMST Earth rotation.  The noiseless
// synthetic radar observables are generated from the real ISS (NORAD 25544)
// reference state in data/tle/sgp4_ref.json propagated under the declared
// two-body model.  Interval arithmetic uses outward rounding at every
// operation.  A 6D interval Krawczyk operator is formed with a weighted
// least-squares left inverse C of the interval Jacobian of H.
//
// If K(X) is strictly inside X then there is a unique initial state in X with
// H(x) = y.  For the exact synthetic measurement realization y, the reference
// state x_true lies in X.  The declared sensor sigma is checked to contain the
// reference truth image; worst-case interval-noise-box uniqueness is not
// claimed.  Fail-closed checks reject tampered observations.
//
// Build: rustc -O --edition 2021 tools/certified_od.rs -o build/certified_od

use std::env;
use std::fs;

const MU: f64 = 398600.4418; // km^3 / s^2
const DT_S: f64 = 5.0;
const EPOCH_BASE_S: f64 = 11820.0;
const EPOCHS: [f64; 8] = [0.0, 30.0, 60.0, 90.0, 120.0, 180.0, 240.0, 270.0];
// Bit 0 = Eglin AN/FPS-85, bit 1 = Haystack Observatory, bit 2 = NASA Wallops.
const EPOCH_MASK: [u8; 8] = [7, 7, 7, 7, 6, 6, 6, 6];
const NSTATIONS: usize = 3;
const NSTATE: usize = 6;
const OBS_PER_TRACK: usize = 4;
const N_TRACKS: usize = 20;
const NOBS: usize = N_TRACKS * OBS_PER_TRACK;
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

// ---------------------------------------------------------------- outward f64
fn next_up(x: f64) -> f64 {
    if x.is_nan() || x == f64::INFINITY {
        return x;
    }
    if x == 0.0 {
        return f64::from_bits(1);
    }
    let bits = x.to_bits();
    if x > 0.0 {
        f64::from_bits(bits + 1)
    } else {
        f64::from_bits(bits - 1)
    }
}

fn next_down(x: f64) -> f64 {
    if x.is_nan() || x == f64::NEG_INFINITY {
        return x;
    }
    if x == 0.0 {
        return -f64::from_bits(1);
    }
    let bits = x.to_bits();
    if x > 0.0 {
        f64::from_bits(bits - 1)
    } else {
        f64::from_bits(bits + 1)
    }
}

#[derive(Clone, Copy, Debug)]
struct Iv {
    lo: f64,
    hi: f64,
}

impl Iv {
    fn point(x: f64) -> Iv {
        assert!(x.is_finite(), "non-finite interval point");
        Iv { lo: x, hi: x }
    }
    fn new(lo: f64, hi: f64) -> Iv {
        assert!(lo.is_finite() && hi.is_finite() && lo <= hi, "bad interval");
        Iv { lo, hi }
    }
    fn mid(&self) -> f64 {
        0.5 * (self.lo + self.hi)
    }
    fn add(self, b: Iv) -> Iv {
        Iv {
            lo: next_down(self.lo + b.lo),
            hi: next_up(self.hi + b.hi),
        }
    }
    fn neg(self) -> Iv {
        Iv {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
    fn sub(self, b: Iv) -> Iv {
        self.add(b.neg())
    }
    fn mul(self, b: Iv) -> Iv {
        let p = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        let mut lo = p[0];
        let mut hi = p[0];
        for &v in &p[1..] {
            if v < lo {
                lo = v;
            }
            if v > hi {
                hi = v;
            }
        }
        Iv {
            lo: next_down(lo),
            hi: next_up(hi),
        }
    }
    fn scale(self, c: f64) -> Iv {
        self.mul(Iv::point(c))
    }
    fn div(self, b: Iv) -> Iv {
        assert!(
            b.lo > 0.0 || b.hi < 0.0,
            "interval division by interval containing zero: [{}, {}]",
            b.lo,
            b.hi
        );
        let p = [
            self.lo / b.lo,
            self.lo / b.hi,
            self.hi / b.lo,
            self.hi / b.hi,
        ];
        let mut lo = p[0];
        let mut hi = p[0];
        for &v in &p[1..] {
            if v < lo {
                lo = v;
            }
            if v > hi {
                hi = v;
            }
        }
        Iv {
            lo: next_down(lo),
            hi: next_up(hi),
        }
    }
    fn sqrt(self) -> Iv {
        assert!(self.lo >= 0.0, "sqrt of negative interval");
        Iv {
            lo: next_down(self.lo.sqrt()),
            hi: next_up(self.hi.sqrt()),
        }
    }
    fn contains(&self, x: f64) -> bool {
        self.lo <= x && x <= self.hi
    }
    fn disjoint(&self, b: &Iv) -> bool {
        self.hi < b.lo || b.hi < self.lo
    }
    fn max_abs(&self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
}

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
    r: [f64; 3], // ECI station position, km
    v: [f64; 3], // ECI station velocity from Earth rotation, km/s
    e: [f64; 3], // ECI east unit vector
    n: [f64; 3], // ECI north unit vector
    u: [f64; 3], // ECI up unit vector (elevation mask checks)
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
    let r = [
        cos_th * xe - sin_th * ye,
        sin_th * xe + cos_th * ye,
        ze,
    ];
    let v = [-OMEGA_EARTH_RAD_S * r[1], OMEGA_EARTH_RAD_S * r[0], 0.0];
    let rotate = |q: [f64; 3]| {
        [
            cos_th * q[0] - sin_th * q[1],
            sin_th * q[0] + cos_th * q[1],
            q[2],
        ]
    };
    let e = rotate([-sin_lon, cos_lon, 0.0]);
    let n = rotate([
        -sin_lat * cos_lon,
        -sin_lat * sin_lon,
        cos_lat,
    ]);
    let u = rotate([
        cos_lat * cos_lon,
        cos_lat * sin_lon,
        sin_lat,
    ]);
    RadarSite { r, v, e, n, u }
}

fn obs_sigma(k: usize) -> f64 {
    match k % OBS_PER_TRACK {
        0 => RANGE_SIGMA_KM,
        1 => RANGE_RATE_SIGMA_KM_S,
        _ => DIR_COSINE_SIGMA,
    }
}

// Krawczyk preconditioner row scale (not a measurement sigma).  Direction
// cosines are emphasized because range-rate strongly constrains radial velocity
// while angles constrain the transverse state; the weights only precondition
// the Krawczyk operator and do not change the declared sensor sigmas.
fn obs_weight(k: usize) -> f64 {
    let alpha = match k % OBS_PER_TRACK {
        0 => 1.0,
        1 => 1.0,
        _ => 10.0,
    };
    alpha / obs_sigma(k)
}

fn radar_dual(st: &State, site: &RadarSite) -> [Dual; OBS_PER_TRACK] {
    let mut rho = [Dual::constant(0.0); 3];
    let mut dv = [Dual::constant(0.0); 3];
    for i in 0..3 {
        rho[i] = st[i].sub(Dual::constant(site.r[i]));
        dv[i] = st[3 + i].sub(Dual::constant(site.v[i]));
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
        .mul(Dual::constant(site.e[0]))
        .add(rho[1].mul(Dual::constant(site.e[1])))
        .add(rho[2].mul(Dual::constant(site.e[2])))
        .div(range);
    let north = rho[0]
        .mul(Dual::constant(site.n[0]))
        .add(rho[1].mul(Dual::constant(site.n[1])))
        .add(rho[2].mul(Dual::constant(site.n[2])))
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

fn propagate_f64(x0: [f64; NSTATE]) -> Vec<[f64; NSTATE]> {
    let mut y = x0;
    let mut out = Vec::with_capacity(EPOCHS.len());
    let mut t = 0.0;
    for &target in EPOCHS.iter() {
        let steps = ((target - t) / DT_S).round() as usize;
        for _ in 0..steps {
            y = rk4_step_f64(y, DT_S);
        }
        out.push(y);
        t = target;
    }
    out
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
    let mut contraction = 0.0f64;
    for i in 0..NSTATE {
        let mut row_sum = 0.0;
        for j in 0..NSTATE {
            row_sum += mm[i][j].max_abs();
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
    obs: &[f64],
    epoch_unix: f64,
) -> bool {
    // Verify the observed radar values lie within the declared sigma of the
    // reference truth interval image.
    let hm_truth = h_value(&point_interval_array(x_truth), epoch_unix);
    for k in 0..NOBS {
        let sigma = obs_sigma(k);
        if (obs[k] - hm_truth[k].mid()).abs() > sigma {
            return false;
        }
    }
    true
}

fn main() {
    let path = env::args()
        .nth(1)
        .unwrap_or_else(|| "data/tle/sgp4_ref.json".to_string());
    let (name, norad, x_ref, source, epoch_unix) = match load_reference_state(&path) {
        Ok(v) => v,
        Err(e) => {
            eprintln!("certified_od: reference load failed: {e}");
            std::process::exit(1);
        }
    };
    // Propagate the real reference state to the radar-pass start epoch.
    let mut x_truth = x_ref;
    for _ in 0..((EPOCH_BASE_S / DT_S).round() as usize) {
        x_truth = rk4_step_f64(x_truth, DT_S);
    }
    let epoch_unix = epoch_unix + EPOCH_BASE_S;

    let truth_epochs = propagate_f64(x_truth);
    let mut truth_meas = Vec::with_capacity(NOBS);
    let mut min_elevation = 180.0f64;
    for (k, &target) in EPOCHS.iter().enumerate() {
        for s in 0..NSTATIONS {
            if EPOCH_MASK[k] & (1u8 << s) == 0 {
                continue;
            }
            let site = station_site(s, epoch_unix + target);
            let meas = radar_obs_f64(&truth_epochs[k], &site);
            truth_meas.extend_from_slice(&meas);
            min_elevation = min_elevation.min(elevation_deg(&truth_epochs[k], &site));
        }
    }
    assert_eq!(truth_meas.len(), NOBS, "truth radar observation count");

    // Noiseless synthetic radar measurement realization; the declared sensor
    // sigma is verified separately against the reference truth image.
    let mut obs: Vec<f64> = Vec::with_capacity(NOBS);
    let mut y = Vec::with_capacity(NOBS);
    for k in 0..NOBS {
        let val = truth_meas[k];
        obs.push(val);
        y.push(Iv::new(val, val));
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
    let pos_r = 0.03;
    let vel_r = 0.0008;
    let mut xbox = [Iv::point(0.0); NSTATE];
    for i in 0..NSTATE {
        let r = if i < 3 { pos_r } else { vel_r };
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
    let truth_in_obs = check_truth_in_observation_intervals(&x_truth, &obs, epoch_unix);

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
    let mut obs_out_of_sigma = obs.clone();
    obs_out_of_sigma[0] += 2.0 * RANGE_SIGMA_KM;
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
                traj_box[k][0].v.sub(Iv::point(site.r[0])),
                traj_box[k][1].v.sub(Iv::point(site.r[1])),
                traj_box[k][2].v.sub(Iv::point(site.r[2])),
            ];
            let range = rho[0]
                .mul(rho[0])
                .add(rho[1].mul(rho[1]))
                .add(rho[2].mul(rho[2]))
                .sqrt();
            let up = rho[0]
                .scale(site.u[0])
                .add(rho[1].scale(site.u[1]))
                .add(rho[2].scale(site.u[2]));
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

    println!("certified_od_model interval_krawczyk_two_body_rk4_radar_geometry");
    println!("certified_od_measurement noiseless_synthetic_radar_geometry_point_realization");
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
    println!("certified_od_satellite {name}");
    println!("certified_od_norad {norad}");
    println!("certified_od_state_dim 6");
    println!("certified_od_observation_dim {NOBS}");
    println!("certified_od_epoch_base_s {EPOCH_BASE_S}");
    println!("certified_od_epochs_s 11820,11850,11880,11910,11940,12000,12060,12090");
    println!("certified_od_rk4_dt_s {DT_S}");
    println!("certified_od_range_sigma_km {RANGE_SIGMA_KM}");
    println!("certified_od_range_rate_sigma_km_s {RANGE_RATE_SIGMA_KM_S}");
    println!("certified_od_dir_cosine_sigma {DIR_COSINE_SIGMA}");
    println!("certified_od_obs_within_declared_sigma {}", if truth_in_obs { 1 } else { 0 });
    println!("certified_od_out_of_sigma_rejected {}", if out_of_sigma_rejected { 1 } else { 0 });
    println!("certified_od_krawczyk_inclusion {}", if kr.inclusion { 1 } else { 0 });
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
        && inconsistent_rejected;
    if ok {
        println!("certified_od_result ok");
    } else {
        println!("certified_od_result fail");
        std::process::exit(2);
    }
}
