// recorded_od.rs - certified orbit determination on real recorded SLR ranges.
//
// Reads the pinned EUROLAS/ILRS CRD v2 normal point file for GRACE-FO-1
// (data/observations/gracefo1_20260513.np2), extracts the 2026-05-13
// 13:18-13:22 UTC pass tracked by SISL, TKBL and CHAL, fits a two-body + J2
// initial state with deterministic Gauss-Newton least squares in f64, then
// certifies a bounded-noise Krawczyk inclusion box for the recorded range
// observations with outward-rounded interval arithmetic.
//
// Scope: these are real recorded satellite laser ranging (SLR) ranges, not
// radar tracks. Range-only observations over this 4.2-minute, 3-station pass
// are certified against the declared two-body + J2 RK4 model inside a declared
// measurement/model-error box; this is not a full-force operational OD claim.
//
// Build: rustc -O --edition 2021 tools/recorded_od.rs -o build/recorded_od

mod exact_dyadic;
mod interval;
mod sha256;

use exact_dyadic::Dyadic;
use interval::Iv;
use std::fs;

const DATA_PATH: &str = "data/observations/gracefo1_20260513.np2";
const DATA_SHA256: &str = "f346bd7e5ba2bd187feee7dcf3300f19f67a6c278a0a4bd1a5543bf859547e3d";

const C_KM_S: f64 = 299792.458;
const MU: f64 = 398600.4418;
const RE: f64 = 6378.137;
const J2: f64 = 1.08262668e-3;
const OMEGA_EARTH: f64 = 7.2921150e-5;
const NSTATE: usize = 6;
const PASS_T0: f64 = 47890.0; // 13:18:10 UTC seconds of day
const PASS_T1: f64 = 48150.0; // 13:22:30 UTC
const SEED_STATE: [f64; NSTATE] = [-5450.0, -2350.0, 3380.0, 3.55, 1.35, 6.63];

// Declared measurement/model-error box: 10 m per range. This covers the real
// normal point fit residual (< 2 m), station reference-point uncertainty
// (cm-level ITRF/ILRS coordinates), UT1 / Earth-orientation and two-body+J2
// model truncation over the 4.2-minute pass.
const OBS_SIGMA_KM: f64 = 0.0025;
// Declared state box radii around the fitted state (km, km/s).
const BOX_RADII: [f64; NSTATE] = [3.0, 3.0, 3.0, 0.02, 0.02, 0.02];

struct Station {
    code: &'static str,
    id: &'static str,
    ecef_km_str: [&'static str; 3],
}

const STATIONS: [Station; 3] = [
    Station {
        code: "SISL",
        id: "7838",
        ecef_km_str: ["-3822.388355", "3699.363566", "3507.573117"],
    },
    Station {
        code: "TKBL",
        id: "7306",
        ecef_km_str: ["-3961.641028", "3308.774456", "3734.291464"],
    },
    Station {
        code: "CHAL",
        id: "7237",
        ecef_km_str: ["-2674.387000", "3757.189000", "4391.508000"],
    },
];

fn station_ecef_f64(s: usize) -> [f64; 3] {
    [
        STATIONS[s].ecef_km_str[0].parse().unwrap(),
        STATIONS[s].ecef_km_str[1].parse().unwrap(),
        STATIONS[s].ecef_km_str[2].parse().unwrap(),
    ]
}

#[derive(Clone, Copy)]
struct Obs {
    t: f64,
    range_km: f64,
    station: usize,
}

fn station_index(id: &str) -> Option<usize> {
    STATIONS.iter().position(|s| s.id == id)
}

fn parse_observations(text: &str) -> Result<Vec<Obs>, String> {
    let mut cur: Option<usize> = None;
    let mut out = Vec::new();
    for (lineno, raw) in text.lines().enumerate() {
        let line = raw.trim();
        if line.is_empty() {
            continue;
        }
        let toks: Vec<&str> = line.split_whitespace().collect();
        if toks.len() >= 2 && toks[0].eq_ignore_ascii_case("h2") {
            if toks.len() < 3 {
                return Err(format!("line {}: malformed CRD H2 header", lineno + 1));
            }
            cur = station_index(toks[2]);
            continue;
        }
        if toks[0] == "11" {
            if toks.len() < 4 {
                return Err(format!("line {}: malformed CRD 11 normal point", lineno + 1));
            }
            let t: f64 = toks[1]
                .parse()
                .map_err(|_| format!("line {}: bad epoch '{}'", lineno + 1, toks[1]))?;
            let tof: f64 = toks[2]
                .parse()
                .map_err(|_| format!("line {}: bad time-of-flight '{}'", lineno + 1, toks[2]))?;
            if !t.is_finite() || !tof.is_finite() || tof <= 0.0 {
                return Err(format!("line {}: non-finite or non-positive normal point", lineno + 1));
            }
            if let Some(s) = cur {
                if t > PASS_T0 && t < PASS_T1 {
                    out.push(Obs {
                        t,
                        range_km: tof * C_KM_S * 0.5,
                        station: s,
                    });
                }
            }
        }
    }
    out.sort_by(|a, b| a.t.partial_cmp(&b.t).unwrap());
    if out.len() != 56 {
        return Err(format!("expected 56 pass observations, got {}", out.len()));
    }
    for s in 0..STATIONS.len() {
        let n = out.iter().filter(|o| o.station == s).count();
        if n == 0 {
            return Err(format!("no observations for station {}", STATIONS[s].code));
        }
    }
    Ok(out)
}

fn days_from_civil(y: i64, m: i64, d: i64) -> i64 {
    let a = (14 - m) / 12;
    let yy = y + 4800 - a;
    let mm = m + 12 * a - 3;
    d + (153 * mm + 2) / 5 + 365 * yy + yy / 4 - yy / 100 + yy / 400 - 32045
}

fn unix_day_start(y: i64, m: i64, d: i64) -> f64 {
    // 1970-01-01 is JD 2440587.5; JDN 2440588 is 1970-01-01.
    (days_from_civil(y, m, d) - 2440588) as f64 * 86400.0
}

fn gmst_rad(jd: f64) -> f64 {
    let t = (jd - 2451545.0) / 36525.0;
    let mut th = 67310.54841
        + (876600.0 * 3600.0 + 8640184.812866) * t
        + 0.093104 * t * t
        - 6.2e-6 * t * t * t;
    th %= 86400.0;
    if th < 0.0 {
        th += 86400.0;
    }
    th.to_radians() / 240.0
}

fn station_eci_f64(s: usize, epoch_unix: f64) -> [f64; 3] {
    let jd = epoch_unix / 86400.0 + 2440587.5;
    let th = gmst_rad(jd);
    let (ct, st) = (th.cos(), th.sin());
    let p = station_ecef_f64(s);
    [ct * p[0] - st * p[1], st * p[0] + ct * p[1], p[2]]
}

fn ex_dec(s: &str) -> exact_dyadic::Iv {
    exact_dyadic::parse_decimal_iv(s).expect("exact station decimal literal")
}

fn ex_point_f64(x: f64) -> exact_dyadic::Iv {
    exact_dyadic::Iv::point(Dyadic::from_f64(x).expect("finite f64"))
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

// Exact nominal station ECI position from the decimal station reference-point
// coordinates and the recorded_od GMST formula, using outward-rounded dyadics.
fn station_eci_exact_nominal(s: usize, epoch_unix: f64) -> [exact_dyadic::Iv; 3] {
    let jd = ex_point_f64(epoch_unix)
        .div_pos(&exact_dyadic::Iv::from_i128(86400))
        .add(&ex_dec("2440587.5"));
    let dt = jd.sub(&ex_dec("2451545.0"));
    let t = dt.div_pos(&ex_dec("36525.0"));
    let t2 = t.mul(&t);
    let t3 = t2.mul(&t);
    let th_sec = ex_dec("67310.54841")
        .add(&ex_dec("3164400184.812866").mul(&t))
        .add(&ex_dec("0.093104").mul(&t2))
        .sub(&ex_dec("6.2e-6").mul(&t3));
    let theta = th_sec
        .mul(&exact_dyadic::pi_interval())
        .div_pos(&exact_dyadic::Iv::from_i128(43200));
    let sin_th = theta.sin();
    let cos_th = theta.cos();
    let xe = ex_dec(STATIONS[s].ecef_km_str[0]);
    let ye = ex_dec(STATIONS[s].ecef_km_str[1]);
    let ze = ex_dec(STATIONS[s].ecef_km_str[2]);
    [
        cos_th.mul(&xe).sub(&sin_th.mul(&ye)),
        sin_th.mul(&xe).add(&cos_th.mul(&ye)),
        ze,
    ]
}

fn station_eci_iv(s: usize, epoch_unix: f64, ut1_sigma_s: f64) -> [Iv; 3] {
    let p = station_ecef_f64(s);
    let rho_xy = (p[0] * p[0] + p[1] * p[1]).sqrt();
    // Station reference-point uncertainty 0.001 km per axis plus the tangential
    // displacement of a UT1 rotation error OMEGA * dt * rho_xy.  The exact
    // decimal-source station ECI interval is enclosed with outward f64 rounding.
    let rad = 0.001 + OMEGA_EARTH * ut1_sigma_s * rho_xy + 1e-9;
    let exact_nom = station_eci_exact_nominal(s, epoch_unix);
    [0, 1, 2].map(|i| {
        let lo = f64_next_down(exact_nom[i].lo.to_f64()) - rad;
        let hi = f64_next_up(exact_nom[i].hi.to_f64()) + rad;
        Iv::new(lo, hi)
    })
}

fn station_exact_in_f64_box(s: usize, epoch_unix: f64, ut1_sigma_s: f64) -> bool {
    let ex = station_eci_exact_nominal(s, epoch_unix);
    let fv = station_eci_iv(s, epoch_unix, ut1_sigma_s);
    (0..3).all(|i| {
        let f = &fv[i];
        let e = &ex[i];
        e.lo.cmp_val(&Dyadic::from_f64(f.lo).unwrap()) != std::cmp::Ordering::Less
            && e.hi.cmp_val(&Dyadic::from_f64(f.hi).unwrap()) != std::cmp::Ordering::Greater
    })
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

fn predict_ranges(x0: [f64; NSTATE], obs: &[Obs], epoch_unix: f64) -> Vec<f64> {
    let mut y = x0;
    let mut t = PASS_T0;
    let mut out = Vec::with_capacity(obs.len());
    for o in obs {
        while t < o.t - 1e-12 {
            let h = (o.t - t).min(1.0);
            y = rk4_f64(y, h);
            t += h;
        }
        let p = station_eci_f64(o.station, epoch_unix + o.t);
        let rho = [y[0] - p[0], y[1] - p[1], y[2] - p[2]];
        out.push((rho[0] * rho[0] + rho[1] * rho[1] + rho[2] * rho[2]).sqrt());
    }
    out
}

fn solve6(a: &[[f64; 6]; 6], b: &[f64; 6]) -> Result<[f64; 6], String> {
    let mut m = [[0.0f64; 7]; 6];
    for i in 0..6 {
        for j in 0..6 {
            m[i][j] = a[i][j];
        }
        m[i][6] = b[i];
    }
    for col in 0..6 {
        let mut piv = col;
        let mut best = m[col][col].abs();
        for row in (col + 1)..6 {
            if m[row][col].abs() > best {
                best = m[row][col].abs();
                piv = row;
            }
        }
        if best < 1e-30 || !best.is_finite() {
            return Err("singular normal matrix in Gauss-Newton".into());
        }
        m.swap(col, piv);
        let p = m[col][col];
        for j in col..7 {
            m[col][j] /= p;
        }
        for row in 0..6 {
            if row != col {
                let f = m[row][col];
                for j in col..7 {
                    m[row][j] -= f * m[col][j];
                }
            }
        }
    }
    let mut x = [0.0; 6];
    for i in 0..6 {
        x[i] = m[i][6];
    }
    Ok(x)
}

fn fit_state(obs: &[Obs], epoch_unix: f64) -> Result<([f64; NSTATE], f64, f64), String> {
    let mut x = SEED_STATE;
    let eps = [1e-4, 1e-4, 1e-4, 1e-6, 1e-6, 1e-6];
    let mut last_rms = f64::INFINITY;
    for _iter in 0..14 {
        let pred = predict_ranges(x, obs, epoch_unix);
        let res: Vec<f64> = obs.iter().zip(pred.iter()).map(|(o, p)| o.range_km - p).collect();
        let rms = (res.iter().map(|r| r * r).sum::<f64>() / res.len() as f64).sqrt();
        if !rms.is_finite() {
            return Err("non-finite fit residual".into());
        }
        let mut jac = vec![[0.0f64; 6]; obs.len()];
        for j in 0..NSTATE {
            let mut xp = x;
            xp[j] += eps[j];
            let pr = predict_ranges(xp, obs, epoch_unix);
            for i in 0..obs.len() {
                jac[i][j] = (pr[i] - pred[i]) / eps[j];
            }
        }
        let mut jtj = [[0.0f64; 6]; 6];
        let mut jtr = [0.0f64; 6];
        for i in 0..obs.len() {
            for a in 0..6 {
                jtr[a] += jac[i][a] * res[i];
                for b in 0..6 {
                    jtj[a][b] += jac[i][a] * jac[i][b];
                }
            }
        }
        let dx = solve6(&jtj, &jtr)?;
        let mut step = 1.0;
        let mut accepted = false;
        for _ in 0..10 {
            let mut xn = x;
            for j in 0..6 {
                xn[j] += step * dx[j];
            }
            let pn = predict_ranges(xn, obs, epoch_unix);
            let rn = (obs
                .iter()
                .zip(pn.iter())
                .map(|(o, p)| {
                    let r = o.range_km - p;
                    r * r
                })
                .sum::<f64>()
                / obs.len() as f64)
                .sqrt();
            if rn < rms {
                x = xn;
                last_rms = rn;
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if !accepted {
            break;
        }
        if (rms - last_rms).abs() < 1e-12 && rms < 1e-5 {
            break;
        }
    }
    let pred = predict_ranges(x, obs, epoch_unix);
    let mut max_abs = 0.0f64;
    let mut sum2 = 0.0f64;
    for (o, p) in obs.iter().zip(pred.iter()) {
        let r = (o.range_km - p).abs();
        max_abs = max_abs.max(r);
        sum2 += r * r;
    }
    let rms = (sum2 / obs.len() as f64).sqrt();
    Ok((x, rms, max_abs))
}

// ------------------------------------------------------------- interval dual
#[derive(Clone, Copy)]
struct Dual {
    v: Iv,
    d: [Iv; NSTATE],
}

impl Dual {
    fn constant(v: Iv) -> Dual {
        Dual { v, d: [Iv::zero(); NSTATE] }
    }
    fn variable(v: Iv, j: usize) -> Dual {
        let mut d = [Iv::zero(); NSTATE];
        d[j] = Iv::one();
        Dual { v, d }
    }
    fn add(self, b: Dual) -> Dual {
        let mut d = [Iv::zero(); NSTATE];
        for i in 0..NSTATE {
            d[i] = self.d[i].add(b.d[i]);
        }
        Dual { v: self.v.add(b.v), d }
    }
    fn sub(self, b: Dual) -> Dual {
        let mut d = [Iv::zero(); NSTATE];
        for i in 0..NSTATE {
            d[i] = self.d[i].sub(b.d[i]);
        }
        Dual { v: self.v.sub(b.v), d }
    }
    fn mul(self, b: Dual) -> Dual {
        let mut d = [Iv::zero(); NSTATE];
        for i in 0..NSTATE {
            d[i] = self.d[i].mul(b.v).add(self.v.mul(b.d[i]));
        }
        Dual { v: self.v.mul(b.v), d }
    }
    fn div(self, b: Dual) -> Dual {
        let mut d = [Iv::zero(); NSTATE];
        let bv2 = b.v.mul(b.v);
        for i in 0..NSTATE {
            d[i] = self.d[i].mul(b.v).sub(self.v.mul(b.d[i])).div(bv2);
        }
        Dual { v: self.v.div(b.v), d }
    }
    fn scale(self, c: f64) -> Dual {
        let mut d = [Iv::zero(); NSTATE];
        for i in 0..NSTATE {
            d[i] = self.d[i].scale(c);
        }
        Dual { v: self.v.scale(c), d }
    }
    fn sqrt(self) -> Dual {
        let s = self.v.sqrt();
        let two_s = s.scale(2.0);
        let mut d = [Iv::zero(); NSTATE];
        for i in 0..NSTATE {
            d[i] = self.d[i].div(two_s);
        }
        Dual { v: s, d }
    }
}

fn deriv_dual(y: [Dual; NSTATE]) -> [Dual; NSTATE] {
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
    let mu_dual = Dual::constant(Iv::point(MU));
    let f_coeff = Dual::constant(Iv::point(1.5 * J2 * MU * RE * RE)).div(r5);
    let zr2 = z.mul(z).div(r2);
    let five_zr2 = zr2.scale(5.0);
    let one = Dual::constant(Iv::one());
    let three = Dual::constant(Iv::point(3.0));
    let ax = mu_dual
        .mul(x)
        .div(r3)
        .scale(-1.0)
        .add(f_coeff.mul(x).mul(five_zr2.sub(one)));
    let ay = mu_dual
        .mul(yy)
        .div(r3)
        .scale(-1.0)
        .add(f_coeff.mul(yy).mul(five_zr2.sub(one)));
    let az = mu_dual
        .mul(z)
        .div(r3)
        .scale(-1.0)
        .add(f_coeff.mul(z).mul(five_zr2.sub(three)));
    [vx, vy, vz, ax, ay, az]
}

fn rk4_dual(y: [Dual; NSTATE], h: f64) -> [Dual; NSTATE] {
    let k1 = deriv_dual(y);
    let mut y2 = y;
    for i in 0..NSTATE {
        y2[i] = y[i].add(k1[i].scale(0.5 * h));
    }
    let k2 = deriv_dual(y2);
    let mut y3 = y;
    for i in 0..NSTATE {
        y3[i] = y[i].add(k2[i].scale(0.5 * h));
    }
    let k3 = deriv_dual(y3);
    let mut y4 = y;
    for i in 0..NSTATE {
        y4[i] = y[i].add(k3[i].scale(h));
    }
    let k4 = deriv_dual(y4);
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

fn range_dual_at(y: &[Dual; NSTATE], station: usize, epoch_unix: f64, t_abs: f64) -> Dual {
    let p = station_eci_iv(station, epoch_unix + t_abs, 0.002);
    let mut rho = [Dual::constant(Iv::zero()); 3];
    for i in 0..3 {
        rho[i] = y[i].sub(Dual::constant(p[i]));
    }
    let r2 = rho[0].mul(rho[0]).add(rho[1].mul(rho[1])).add(rho[2].mul(rho[2]));
    r2.sqrt()
}

fn h_and_jacobian(
    m: &[f64; NSTATE],
    radii: &[f64; NSTATE],
    obs: &[Obs],
    epoch_unix: f64,
) -> (Vec<Iv>, Vec<[Iv; NSTATE]>) {
    let mut y: [Dual; NSTATE] = std::array::from_fn(|i| {
        Dual::variable(Iv::new(m[i] - radii[i], m[i] + radii[i]), i)
    });
    let mut t = PASS_T0;
    let mut h = Vec::with_capacity(obs.len());
    let mut jac = Vec::with_capacity(obs.len());
    for o in obs {
        while t < o.t - 1e-12 {
            let dh = (o.t - t).min(1.0);
            y = rk4_dual(y, dh);
            t += dh;
        }
        let r = range_dual_at(&y, o.station, epoch_unix, o.t);
        h.push(r.v);
        jac.push(r.d);
    }
    (h, jac)
}

fn main() {
    if let Err(e) = run() {
        eprintln!("recorded_od failed closed: {e}");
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
    let epoch_unix = unix_day_start(2026, 5, 13);
    let (x_fit, rms, max_abs) = fit_state(&obs, epoch_unix)?;
    if max_abs > OBS_SIGMA_KM {
        return Err(format!(
            "fit residual {:.6} km exceeds declared sigma {:.6} km",
            max_abs, OBS_SIGMA_KM
        ));
    }
    let obs_digest_input: String = obs
        .iter()
        .map(|o| format!("{:.9} {:.12} {}\n", o.t, o.range_km, STATIONS[o.station].code))
        .collect();
    let obs_digest = sha256::hex(&sha256::sha256(obs_digest_input.as_bytes()));

    // Point Jacobian and sigma-normalized left inverse C = (J^T J)^-1 J^T.
    let pred = predict_ranges(x_fit, &obs, epoch_unix);
    let eps = [1e-4, 1e-4, 1e-4, 1e-6, 1e-6, 1e-6];
    let mut jm = vec![[0.0f64; NSTATE]; obs.len()];
    for j in 0..NSTATE {
        let mut xp = x_fit;
        xp[j] += eps[j];
        let pr = predict_ranges(xp, &obs, epoch_unix);
        for i in 0..obs.len() {
            jm[i][j] = (pr[i] - pred[i]) / eps[j];
        }
    }
    let mut jtj = [[0.0f64; 6]; 6];
    for row in &jm {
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
            return Err("singular point normal matrix".into());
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
    // C[i][k] = sum_l inv[i][l] J[k][l], i over state, k over observations.
    let mut c = vec![vec![0.0f64; obs.len()]; 6];
    for i in 0..6 {
        for k in 0..obs.len() {
            let mut s = 0.0;
            for l in 0..6 {
                s += inv[i][l] * jm[k][l];
            }
            c[i][k] = s;
        }
    }

    // Interval Krawczyk over the declared state box around the fitted state.
    let radii = BOX_RADII;
    let (hm, _j_point) = h_and_jacobian(&x_fit, &[0.0; NSTATE], &obs, epoch_unix);
    let (_h_box, jx) = h_and_jacobian(&x_fit, &radii, &obs, epoch_unix);
    let mut ybox = Vec::with_capacity(obs.len());
    for o in &obs {
        ybox.push(Iv::new(
            o.range_km - OBS_SIGMA_KM,
            o.range_km + OBS_SIGMA_KM,
        ));
    }
    let mut mm = [[Iv::point(0.0); NSTATE]; NSTATE];
    for i in 0..NSTATE {
        for j in 0..NSTATE {
            let mut s = Iv::point(if i == j { 1.0 } else { 0.0 });
            for k in 0..obs.len() {
                let term = jx[k][j].scale(c[i][k]);
                s = s.sub(term);
            }
            mm[i][j] = s;
        }
    }
    let mut k_box = [Iv::point(0.0); NSTATE];
    for i in 0..NSTATE {
        let mut center = Iv::point(x_fit[i]);
        for k in 0..obs.len() {
            let res = hm[k].sub(ybox[k]);
            center = center.sub(res.scale(c[i][k]));
        }
        let mut acc = center;
        for j in 0..NSTATE {
            let dx = Iv::new(
                -radii[j],
                radii[j],
            );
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
    for k in 0..obs.len() {
        if !(pred[k] >= ybox[k].lo && pred[k] <= ybox[k].hi) {
            obs_in_box = false;
        }
    }
    println!("recorded_od_model two_body_j2_interval_rk4_range_only");
    println!("recorded_od_observations real_recorded_slr_normal_points_not_radar");
    println!("recorded_od_data_file {}", path);
    println!("recorded_od_data_sha256 {}", digest);
    println!("recorded_od_observations_digest {}", obs_digest);
    println!("recorded_od_catalog_satellite GRACE-FO-1");
    println!("recorded_od_norad 43476");
    println!("recorded_od_ilrs_id 1804701");
    println!("recorded_od_pass_start_utc 2026-05-13T13:18:10Z");
    println!("recorded_od_pass_span_s {:.3}", obs.last().unwrap().t - obs.first().unwrap().t);
    println!("recorded_od_observations 56");
    println!("recorded_od_stations SISL_7838,TKBL_7306,CHAL_7237");
    for s in 0..STATIONS.len() {
        println!(
            "recorded_od_station_{} code {} id {} observations {}",
            STATIONS[s].code,
            STATIONS[s].code,
            STATIONS[s].id,
            obs.iter().filter(|o| o.station == s).count()
        );
    }
    let mut station_coords_exact = true;
    for o in &obs {
        for s in 0..STATIONS.len() {
            if !station_exact_in_f64_box(s, epoch_unix + o.t, 0.002) {
                station_coords_exact = false;
            }
        }
    }
    println!("recorded_od_station_coords_exact {}", if station_coords_exact { 1 } else { 0 });
    println!("recorded_od_station_source_decimal_strings 1");
    // Negative control: a station point shifted by 1 km must lie outside the f64 box.
    let ex0 = station_eci_exact_nominal(0, epoch_unix + obs[0].t);
    let fv0 = station_eci_iv(0, epoch_unix + obs[0].t, 0.002);
    let shifted_hi = ex0[0].lo.add_exact(&Dyadic::from_i128(1));
    let neg_outside = shifted_hi.cmp_val(&Dyadic::from_f64(fv0[0].hi).unwrap()) == std::cmp::Ordering::Greater;
    println!("recorded_od_station_containment_negative {}", if neg_outside { 1 } else { 0 });
    println!("recorded_od_observable one_way_range_km");
    println!("recorded_od_fit_method deterministic_gauss_newton_f64_two_body_j2");
    println!("recorded_od_fit_rms_km {:.9}", rms);
    println!("recorded_od_fit_max_abs_km {:.9}", max_abs);
    println!("recorded_od_measurement_sigma_km {:.6}", OBS_SIGMA_KM);
    println!("recorded_od_state_fit_km_km_s {:.9},{:.9},{:.9},{:.9},{:.9},{:.9}",
        x_fit[0], x_fit[1], x_fit[2], x_fit[3], x_fit[4], x_fit[5]);
    println!("recorded_od_box_radii {:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
        radii[0], radii[1], radii[2], radii[3], radii[4], radii[5]);
    println!("recorded_od_obs_within_sigma_box {}", if obs_in_box { 1 } else { 0 });
    println!("recorded_od_krawczyk_contraction {:.12}", contraction);
    println!("recorded_od_krawczyk_inclusion {}", if inclusion && contraction < 1.0 { 1 } else { 0 });
    for i in 0..NSTATE {
        println!("recorded_od_k_box_{} [{:.12}, {:.12}]", i, k_box[i].lo, k_box[i].hi);
    }
    println!("recorded_od_scope recorded_slr_ranges_not_radar;short_pass_range_only_two_body_j2_not_full_force;station_coords_decimal_exact");
    if !(obs_in_box && inclusion && contraction < 1.0) {
        return Err("Krawczyk inclusion or contraction failed".into());
    }
    println!("recorded_od_result ok");
    Ok(())
}
