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
// 10x the nominal initial MASTER-8 population.
//
// Build: rustc -O --edition 2021 tools/kessler_equilibrium.rs -o build/kessler_equilibrium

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

fn dn(x: f64) -> f64 {
    if x.is_finite() {
        x.next_down()
    } else {
        x
    }
}

fn up(x: f64) -> f64 {
    if x.is_finite() {
        x.next_up()
    } else {
        x
    }
}

#[derive(Clone, Copy, Debug)]
struct Iv {
    lo: f64,
    hi: f64,
}

impl Iv {
    fn new(lo: f64, hi: f64) -> Self {
        Iv { lo, hi }
    }
    fn zero() -> Self {
        Iv { lo: 0.0, hi: 0.0 }
    }
    fn one() -> Self {
        Iv { lo: 1.0, hi: 1.0 }
    }
    fn exact(x: f64) -> Self {
        Iv { lo: x, hi: x }
    }
    fn from_decimal(s: &str) -> Result<Self, String> {
        let x: f64 = s
            .trim()
            .parse()
            .map_err(|e| format!("invalid decimal '{s}': {e}"))?;
        if !x.is_finite() {
            return Err(format!("non-finite decimal '{s}'"));
        }
        Ok(Iv {
            lo: dn(x),
            hi: up(x),
        })
    }
    fn mid(self) -> f64 {
        self.lo + (self.hi - self.lo) * 0.5
    }
    fn ok(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
    }
    fn add(self, o: Iv) -> Iv {
        let lo_raw = self.lo + o.lo;
        let hi_raw = self.hi + o.hi;
        let lo = if lo_raw == 0.0 { 0.0 } else { dn(lo_raw) };
        let hi = if hi_raw == 0.0 { 0.0 } else { up(hi_raw) };
        Iv { lo, hi }
    }
    fn sub(self, o: Iv) -> Iv {
        let lo_raw = self.lo - o.hi;
        let hi_raw = self.hi - o.lo;
        let lo = if lo_raw == 0.0 { 0.0 } else { dn(lo_raw) };
        let hi = if hi_raw == 0.0 { 0.0 } else { up(hi_raw) };
        Iv { lo, hi }
    }
    fn mul(self, o: Iv) -> Iv {
        if !self.ok() || !o.ok() {
            return Iv::new(f64::NAN, f64::NAN);
        }
        let cands = [
            self.lo * o.lo,
            self.lo * o.hi,
            self.hi * o.lo,
            self.hi * o.hi,
        ];
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for c in cands {
            if c < lo {
                lo = c;
            }
            if c > hi {
                hi = c;
            }
        }
        Iv {
            lo: if lo == 0.0 { 0.0 } else { dn(lo) },
            hi: if hi == 0.0 { 0.0 } else { up(hi) },
        }
    }
    fn div(self, o: Iv) -> Iv {
        if !self.ok() || !o.ok() || o.lo <= 0.0 || o.hi <= 0.0 {
            return Iv::new(f64::NAN, f64::NAN);
        }
        let cands = [
            self.lo / o.lo,
            self.lo / o.hi,
            self.hi / o.lo,
            self.hi / o.hi,
        ];
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for c in cands {
            if c < lo {
                lo = c;
            }
            if c > hi {
                hi = c;
            }
        }
        Iv {
            lo: if lo == 0.0 { 0.0 } else { dn(lo) },
            hi: if hi == 0.0 { 0.0 } else { up(hi) },
        }
    }
    fn mul_nonneg_lo(self, o: Iv) -> f64 {
        // Both operands are guaranteed nonnegative; one-sided outward rounding.
        let a = if self.lo <= 0.0 { 0.0 } else { dn(self.lo) };
        let b = if o.lo <= 0.0 { 0.0 } else { dn(o.lo) };
        let prod = a * b;
        if prod <= 0.0 {
            0.0
        } else {
            dn(prod)
        }
    }
    fn mul_nonneg_hi(self, o: Iv) -> f64 {
        if self.hi <= 0.0 || o.hi <= 0.0 {
            return 0.0;
        }
        up(up(self.hi) * up(o.hi))
    }
}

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

fn col_f64(line: &str, a: usize, b: usize) -> f64 {
    line[a..b].trim().parse::<f64>().unwrap_or(0.0)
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

fn parse_tle_group(text: &str, out: &mut Vec<Sat>) -> usize {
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
            if l1.len() >= 63 && l2.len() >= 63 {
                let satnum = l1[2..7].trim().to_string();
                let inc_deg = col_f64(l2, 8, 16);
                let ecc_digits = l2[26..33].trim();
                let ecc = format!("0.{ecc_digits}").parse::<f64>().unwrap_or(0.0);
                let n_rev_day = col_f64(l2, 52, 63);
                if n_rev_day > 0.0 && inc_deg >= 0.0 {
                    let n_rad_s = n_rev_day * 2.0 * PI / 86400.0;
                    let a = (MU / (n_rad_s * n_rad_s)).powf(1.0 / 3.0);
                    let alt_km = a - 6378.137;
                    let vel = state_velocity(
                        a,
                        ecc,
                        inc_deg,
                        col_f64(l2, 17, 25),
                        col_f64(l2, 34, 42),
                        col_f64(l2, 43, 51),
                    );
                    if vel.iter().all(|x| x.is_finite()) && alt_km.is_finite() {
                        out.push(Sat {
                            satnum,
                            alt_km,
                            vel_km_s: vel,
                        });
                        added += 1;
                    }
                }
            }
            i += 2;
        } else {
            i += 1;
        }
    }
    added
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
        let n = parse_tle_group(&text, &mut tmp);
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
        return Iv::new(f64::NAN, f64::NAN);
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
fn perron_collatz_bounds(p: &[Vec<Iv>]) -> Result<(f64, f64), String> {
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
    Ok((rho_lo, rho_hi))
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

fn main() {
    if let Err(e) = run() {
        eprintln!("kessler_equilibrium FAIL: {e}");
        std::process::exit(1);
    }
}

fn run() -> Result<(), String> {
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
    let (collapse_lo, collapse_hi) = collapse_bracket(&p_main, &n0, threshold)?;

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
        println!("kessler_rho_lo {:.12}", rho_lo);
        println!("kessler_rho_hi {:.12}", rho_hi);
        println!("kessler_growth_certified {}", if growth { 1 } else { 0 });
        println!("kessler_decay_certified {}", if decay { 1 } else { 0 });
        println!("kessler_collapse_year_lo {collapse_lo}");
        println!("kessler_collapse_year_hi {collapse_hi}");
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
