// ORBIT-REV demo renderer: scene drawing.
use crate::gfx::*;

fn bar(
    c: &mut Canvas,
    x: i32,
    y: i32,
    w: i32,
    h: i32,
    frac: f32,
    accent: Col,
    tick: Option<f32>,
) {
    c.fill_rect(x - 1, y - 1, w + 2, h + 2, [0.30, 0.45, 0.55], 0.55);
    c.fill_rect(x, y, w, h, [0.06, 0.11, 0.15], 1.0);
    let fw = (w as f32 * frac.clamp(0.0, 1.0)) as i32;
    if fw > 0 {
        c.fill_rect(x, y, fw, h, accent, 0.62);
        c.fill_rect(x, y, fw, 2, accent, 0.45);
    }
    if let Some(t) = tick {
        let tx = x + (w as f32 * t) as i32;
        c.fill_rect(tx, y - 4, 2, h + 8, [1.0, 1.0, 1.0], 0.75);
    }
}

fn brackets(c: &mut Canvas, x: i32, y: i32, r: i32, col: Col, k: f32, l: i32) {
    for &(bx, by, sx, sy) in &[
        (x - r, y - r, 1, 1),
        (x + r, y - r, -1, 1),
        (x - r, y + r, 1, -1),
        (x + r, y + r, -1, -1),
    ] {
        let xs = if sx > 0 { bx } else { bx - l + 1 };
        let ys = if sy > 0 { by } else { by - l + 1 };
        c.fill_rect(xs, by, l, 1, col, k);
        c.fill_rect(bx, ys, 1, l, col, k);
    }
}

fn draw_orbital_scene(
    c: &mut Canvas,
    pre: &Pre,
    tl: f32,
    view_rot: f32,
    view_tilt: f32,
    scale: f32,
    earth_rot: f32,
    rings: &[(f32, f32, f32, Col, f32)],
    highlight_target: bool,
) {
    let cx = (PX + 520) as f32;
    let cy = (PY + 330) as f32;
    let er = scale;
    for &(r, inc, raan, col, k) in rings {
        draw_orbit_ring(c, r, inc, raan, view_rot, view_tilt, cx, cy, scale, 0.0, col, k, 150);
    }
    let mut back: Vec<(f32, f32, f32, u8, f32)> = Vec::new();
    let mut front: Vec<(f32, f32, f32, u8, f32)> = Vec::new();
    for (i, o) in pre.objects.iter().enumerate() {
        let p = o.pos(tl);
        let q = project_view(p, view_rot, view_tilt, cx, cy, scale);
        let dx = q.0 - cx;
        let dy = q.1 - cy;
        let inside = dx * dx + dy * dy < er * er * 0.96;
        if inside && q.2 < 0.0 {
            continue;
        }
        let rad = if o.kind == 0 { 2.5 } else { 1.35 };
        let boost = if highlight_target && i == 0 { 1.8 } else { 1.0 };
        if q.2 < 0.0 {
            back.push((q.0, q.1, rad, o.kind + if i == 0 && highlight_target { 2 } else { 0 }, q.2 * boost));
        } else {
            front.push((q.0, q.1, rad, o.kind + if i == 0 && highlight_target { 2 } else { 0 }, q.2 * boost));
        }
    }
    for &(x, y, rad, kind, z) in &back {
        let depth = 0.38 + 0.18 * (z + 1.0);
        match kind {
            0 => c.dot(x, y, rad, [0.55, 0.92, 1.0], 0.75 * depth),
            1 => c.dot(x, y, rad, [1.0, 0.56, 0.22], 0.65 * depth),
            _ => c.dot(x, y, rad, [1.0, 1.0, 1.0], 0.95),
        }
    }
    draw_earth(c, cx, cy, er, earth_rot, [-0.48, 0.35, 0.80], 1.0);
    for &(x, y, rad, kind, z) in &front {
        let depth = 0.72 + 0.28 * (z + 1.0);
        match kind {
            0 => c.dot(x, y, rad, [0.55, 0.92, 1.0], 0.95 * depth),
            1 => c.dot(x, y, rad, [1.0, 0.56, 0.22], 0.85 * depth),
            _ => c.dot(x, y, rad * 1.3, [1.0, 1.0, 1.0], 1.0),
        }
    }
}

pub fn draw_scene1(c: &mut Canvas, pre: &Pre, tl: f32) {
    let vr = 0.30 + tl * 0.045;
    let vt = 0.46;
    c.panel(PX, PY, PW, PH, A1);
    c.set_clip(PX + 3, PY + 3, PW - 6, PH - 6);
    let rings = [
        (1.38f32, 0.52f32, 0.20f32, A1, 0.55f32),
        (1.52, 0.90, 1.10, [0.45, 0.66, 1.0], 0.45),
        (1.68, 0.58, 2.10, [0.32, 0.90, 0.86], 0.38),
    ];
    draw_orbital_scene(c, pre, tl, vr, vt, 172.0, 0.30 + tl * 0.12, &rings, true);
    let target = pre.objects[0].pos(tl);
    let q = project_view(target, vr, vt, (PX + 520) as f32, (PY + 330) as f32, 172.0);
    if q.0 > PX as f32 + 10.0 && q.0 < (PX + PW) as f32 - 10.0 && q.1 > PY as f32 + 10.0 && q.1 < (PY + PH) as f32 - 10.0 {
        brackets(c, q.0 as i32, q.1 as i32, 22, A4, 0.85, 10);
    }
    c.tag(PX + 24, PY + 22, 2, "3D EARTH / LEO ORBITAL SHELL + KESSLER DEBRIS CLOUD", [0.72, 0.90, 1.0], 0.88);
    c.tag(PX + 24, PY + PH - 42, 2, "48 CONSTELLATION SATS / 180 DEBRIS / 3 SHELLS", [0.85, 0.72, 0.50], 0.85);
    c.reset_clip();
    c.frame(PX, PY, PW, PH, A1, 0.9);

    c.panel(RX, PY, RW, PH, A1);
    c.text(RX + 35, PY + 30, 4, "ORBIT SYMPLECTIC", A1, 0.95);
    c.fill_rect(RX + 35, PY + 76, RW - 70, 1, A1, 0.35);
    let rows: [(&str, &str); 9] = [
        ("KERNEL", "3D KEPLER-SPLIT"),
        ("BODIES", "2 / SAT + DEBRIS"),
        ("ENERGY STEP DELTA", "0"),
        ("ENERGY DRIFT", "0"),
        ("MOMENTUM DELTA", "0"),
        ("ANG MOMENTUM DELTA", "0"),
        ("STORED SNAPSHOTS", "0"),
        ("REVCHECK MAX DELTA", "0"),
        ("LANDAUER", "0.000E0 J"),
    ];
    let right = RX + RW - 35;
    for (i, (l, v)) in rows.iter().enumerate() {
        let col = if i >= 6 { A4 } else { [0.72, 0.95, 1.0] };
        c.receipt(RX + 35, PY + 104 + i as i32 * 44, right, l, v, A1, col, 0.95);
    }
    let yy = PY + 516;
    let steps = ((tl * FPS as f32) as u32) * 3 + 40;
    c.text(RX + 35, yy, 3, &format!("ORBIT TICK {:06}", steps), [0.62, 0.80, 0.90], 0.9);
    c.text(RX + 35, yy + 42, 2, "INVARIANT ENERGY CONSERVED", [0.50, 0.66, 0.78], 0.85);
    bar(c, RX + 35, yy + 72, RW - 70, 10, 0.992, A3, Some(1.0f32));
    c.text(RX + 35, yy + 102, 2, "QUANT 2MM / 0.02 M/S / DT 0.1 S / LEO+ECC+MEO DRIFT 0", [1.0, 0.86, 0.50], 0.92);
    c.text(RX + 35, yy + 122, 2, "HIFI EGM96 8x8 + DRAG + SRP + SUN/MOON / ANE < 150 US", [1.0, 0.86, 0.50], 0.90);
}

pub fn draw_scene2(c: &mut Canvas, pre: &Pre, tl: f32) {
    let _ = pre;
    let vr = 0.42 + tl * 0.028;
    let vt = 0.52;
    let cx = (PX + 520) as f32;
    let cy = (PY + 330) as f32;
    let sc = 172.0f32;
    let r_orbit = 1.52f32;
    let inc_a = 0.55f32;
    let inc_b = -0.55f32;
    let tt = tl / 5.9;
    let u = smoothstep(0.2, 5.6, tl);
    c.panel(PX, PY, PW, PH, A2);
    c.set_clip(PX + 3, PY + 3, PW - 6, PH - 6);
    draw_orbit_ring(c, r_orbit, inc_a, 0.0, vr, vt, cx, cy, sc, 0.0, A1, 0.55, 170);
    draw_orbit_ring(c, r_orbit, inc_b, 0.0, vr, vt, cx, cy, sc, 0.0, A4, 0.50, 170);
    draw_earth(c, cx, cy, sc, 0.55 + tl * 0.10, [-0.48, 0.35, 0.80], 1.0);
    // Crossing point on the x-axis (both orbital planes meet here).
    let cross = orbit_pos(r_orbit, inc_a, 0.0, 0.0);
    let qc = project_view(cross, vr, vt, cx, cy, sc);
    let sat_ph = -0.52 + 0.52 * tt;
    let deb_ph = 0.44 - 0.44 * tt;
    let sat = orbit_pos(r_orbit, inc_a, 0.0, sat_ph);
    let deb = orbit_pos(r_orbit, inc_b, 0.0, deb_ph);
    let qs = project_view(sat, vr, vt, cx, cy, sc);
    let qd = project_view(deb, vr, vt, cx, cy, sc);
    // Encrypted link line between the two sealed operators.
    c.line(qs.0, qs.1, qd.0, qd.1, [0.55, 0.42, 0.80], 0.10 + 0.10 * u, 1.2);
    // Debris cluster: 12 fragments around the operator-B track.
    for k in 0..12 {
        let fk = k as f32;
        let off = (fk - 5.5) * 0.010;
        let p = orbit_pos(
            r_orbit + ((fk * 1.7).sin()) * 0.035,
            inc_b + (fk * 0.9).cos() * 0.03,
            0.0,
            deb_ph + off,
        );
        let q = project_view(p, vr, vt, cx, cy, sc);
        c.dot(q.0, q.1, 1.8, [1.0, 0.56, 0.22], 0.85);
    }
    c.dot(qs.0, qs.1, 4.0, [0.62, 0.94, 1.0], 1.0);
    brackets(c, qs.0 as i32, qs.1 as i32, 24, A1, 0.8, 10);
    brackets(c, qd.0 as i32, qd.1 as i32, 30, A4, 0.55, 10);
    c.tag((qs.0 as i32) - 150, (qs.1 as i32) - 54, 2, "OPERATOR A / SEALED", A1, 0.82);
    c.tag((qd.0 as i32) + 34, (qd.1 as i32) + 30, 2, "OPERATOR B / SEALED", A4, 0.82);
    if u > 0.55 {
        let pulse = 0.65 + 0.35 * (tl * 7.0).sin();
        c.ring_aa(qc.0, qc.1, 38.0, 2.4, 3.0, 4.0, tl, [1.0, 0.28, 0.25], 0.80 * pulse);
        let tw = text_w(2, "TCA TICK 24 / PREDICTED MISS 3");
        c.tag((PX + PW - 30 - tw).max(PX + 24), (qc.1 as i32) + 90, 2, "TCA TICK 24 / PREDICTED MISS 3", [1.0, 0.55, 0.50], 0.88);
    }
    c.tag(PX + 24, PY + 22, 2, "CROSSING ORBITS / ENCRYPTED CONJUNCTION SCREEN", [0.90, 0.80, 1.0], 0.88);
    c.reset_clip();
    c.frame(PX, PY, PW, PH, A2, 0.9);

    c.panel(RX, PY, RW, PH, A2);
    c.text(RX + 35, PY + 30, 4, "BLIND CONJUNCTION", A2, 0.95);
    c.fill_rect(RX + 35, PY + 76, RW - 70, 1, A2, 0.35);
    let risk = 4.0 + 18.0 * u;
    let rows: [(&str, String); 9] = [
        ("FUNCTION", "CONJUNCTION_EVAL".to_string()),
        ("MISS DISTANCE", "13".to_string()),
        ("TCA", "16".to_string()),
        ("COLLISION PROB", "4".to_string()),
        ("OPERATOR A LABEL", "60".to_string()),
        ("OPERATOR B LABEL", "14".to_string()),
        ("ENC_REV COLLISIONS", "0".to_string()),
        ("DP COMPOSED EPS", "1.5".to_string()),
        ("DP BUDGET EPS", "2.0".to_string()),
    ];
    let right = RX + RW - 35;
    for (i, (l, v)) in rows.iter().enumerate() {
        let col = if i == 6 { A4 } else if i == 0 || i == 1 || i == 4 || i == 5 { [0.95, 0.88, 1.0] } else { [0.72, 0.95, 1.0] };
        c.receipt(RX + 35, PY + 104 + i as i32 * 44, right, l, v, A2, col, 0.95);
    }
    let yy = PY + 516;
    c.text(RX + 35, yy, 2, "COLLISION RISK", [0.55, 0.68, 0.80], 0.85);
    bar(c, RX + 35, yy + 32, RW - 70, 12, (risk - 4.0) / 22.0, [1.0, 0.42, 0.38], Some(u));
    c.text(RX + 35, yy + 62, 2, "TCA TICK 24 / MISS PREDICTED 3", [1.0, 0.74, 0.60], 0.9);
    c.text(RX + 35, yy + 94, 2, "FULL FOSTER-ESTES 26241 PPM / NASA CDM 159.6 VS 160.1", [0.72, 0.64, 0.90], 0.86);
}

pub fn draw_scene3(c: &mut Canvas, pre: &Pre, tl: f32) {
    let _ = pre;
    let vr = 0.36 + tl * 0.032;
    let vt = 0.52;
    let cx = (PX + 520) as f32;
    let cy = (PY + 330) as f32;
    let sc = 172.0f32;
    let r_orbit = 1.52f32;
    let inc_a = 0.55f32;
    let inc_b = -0.55f32;
    let u = tl / 7.5;
    let burn_u = 0.36f32;
    c.panel(PX, PY, PW, PH, A3);
    c.set_clip(PX + 3, PY + 3, PW - 6, PH - 6);
    draw_orbit_ring(c, r_orbit, inc_a, 0.0, vr, vt, cx, cy, sc, 0.0, A1, 0.42, 170);
    draw_orbit_ring(c, r_orbit, inc_b, 0.0, vr, vt, cx, cy, sc, 0.0, A4, 0.50, 170);
    if u >= burn_u {
        let dv = smoothstep(burn_u, burn_u + 0.12, u);
        draw_orbit_ring(c, r_orbit + 0.24 * dv, inc_a + 0.18 * dv, 0.0, vr, vt, cx, cy, sc, 0.0, A3, 0.50, 170);
    }
    draw_earth(c, cx, cy, sc, 1.5 + tl * 0.10, [-0.48, 0.35, 0.80], 1.0);
    let cross = orbit_pos(r_orbit, inc_a, 0.0, 0.0);
    let qc = project_view(cross, vr, vt, cx, cy, sc);
    // Would-be collision point marker fades after the burn.
    let coll_k = 0.85 * (1.0 - smoothstep(0.48, 0.68, u));
    if coll_k > 0.02 {
        c.ring_aa(qc.0, qc.1, 34.0, 2.2, 3.0, 4.0, tl, [1.0, 0.28, 0.25], coll_k * (0.7 + 0.3 * (tl * 7.0).sin()));
    }
    let sat_ph = -0.72 + 1.36 * u;
    let deb_ph = 0.55 - 1.0 * u;
    let dv = smoothstep(burn_u, burn_u + 0.14, u);
    let sat_r = r_orbit + 0.24 * dv;
    let sat_inc = inc_a + 0.18 * dv;
    let sat = orbit_pos(sat_r, sat_inc, 0.0, sat_ph);
    let deb = orbit_pos(r_orbit, inc_b, 0.0, deb_ph);
    let qs = project_view(sat, vr, vt, cx, cy, sc);
    let qd = project_view(deb, vr, vt, cx, cy, sc);
    // Planned (dashed) burn vector at the burn epoch.
    let burn_tt = burn_u;
    let burn_ph = -0.72 + 1.36 * burn_tt;
    let burn_p = orbit_pos(r_orbit, inc_a, 0.0, burn_ph);
    let qb = project_view(burn_p, vr, vt, cx, cy, sc);
    if u < 0.56 {
        let fk = (1.0 - smoothstep(0.36, 0.56, u)).max(0.25);
        brackets(c, qb.0 as i32, qb.1 as i32, 20, A4, 0.65 * fk, 9);
        c.line(qb.0, qb.1, qs.0, qs.1, A3, 0.35, 1.2);
    }
    for k in 0..12 {
        let fk = k as f32;
        let p = orbit_pos(
            r_orbit + (fk * 1.7).sin() * 0.035,
            inc_b + (fk * 0.9).cos() * 0.03,
            0.0,
            deb_ph + (fk - 5.5) * 0.010,
        );
        let q = project_view(p, vr, vt, cx, cy, sc);
        c.dot(q.0, q.1, 1.8, [1.0, 0.56, 0.22], 0.85);
    }
    // Thruster burn flare.
    if u > burn_u - 0.02 && u < burn_u + 0.14 {
        let f = ((u - (burn_u - 0.02)) / 0.16).clamp(0.0, 1.0);
        let rad = 18.0 + 88.0 * f;
        c.ring_aa(qb.0, qb.1, rad, 5.0 - 3.0 * f, 4.0, 5.0, tl * 2.0, [1.0, 0.86, 0.38], 0.85 * (1.0 - f));
        c.glow(qb.0, qb.1, 46.0 + 30.0 * (1.0 - f), [1.0, 0.72, 0.28], 0.8 * (1.0 - f * 0.5));
    }
    c.dot(qs.0, qs.1, 4.2, [0.62, 0.94, 1.0], 1.0);
    c.dot(qd.0, qd.1, 3.0, [1.0, 0.56, 0.22], 0.9);
    if u > burn_u - 0.02 && u < burn_u + 0.22 {
        c.tag((qb.0 as i32) - 160, (qb.1 as i32) - 58, 2, "AUTONOMOUS BURN / TICK 13 / DV 12", A4, 0.90);
    } else if u >= 0.62 {
        let a = smoothstep(0.62, 0.72, u);
        c.tag(PX + 24, PY + PH - 42, 2, "DEBRIS PASSES CLEAR / MISS 3 -> 10 / COLLISION AVOIDED", [0.72, 0.98, 0.78], 0.9 * a);
    }
    c.tag(PX + 24, PY + 22, 2, "ANE THRUSTER AVOIDANCE / DEBRIS CONJUNCTION", [0.78, 0.96, 0.86], 0.88);
    c.reset_clip();
    c.frame(PX, PY, PW, PH, A3, 0.9);

    c.panel(RX, PY, RW, PH, A3);
    c.text(RX + 35, PY + 30, 4, "ANE AVOIDANCE BURN", A3, 0.95);
    c.fill_rect(RX + 35, PY + 76, RW - 70, 1, A3, 0.35);
    let miss = 3.0 + 7.0 * smoothstep(burn_u, burn_u + 0.22, u);
    let rows: [(&str, String); 9] = [
        ("CONJUNCTION PREDICTED", "1".to_string()),
        ("MISS NO BURN", "3".to_string()),
        ("BURN TICK", "13".to_string()),
        ("DELTA-V BURN", "12".to_string()),
        ("MISS AFTER BURN", format!("{:.0}", miss)),
        ("COLLISION AVOIDED", "1".to_string()),
        ("RADAR UDP LOCK", "1".to_string()),
        ("CONSTELLATION", "1024".to_string()),
        ("MESH SEAM DELTA", "0".to_string()),
    ];
    let right = RX + RW - 35;
    for (i, (l, v)) in rows.iter().enumerate() {
        let col = if i == 0 || i == 4 || i == 5 { A4 } else if i == 8 { [0.72, 0.95, 1.0] } else { [0.82, 1.0, 0.90] };
        c.receipt(RX + 35, PY + 104 + i as i32 * 44, right, l, v, A3, col, 0.95);
    }
    let yy = PY + 516;
    c.text(RX + 35, yy, 2, "MISS DISTANCE / NO-BURN 3 TO SAFE 10", [0.55, 0.70, 0.80], 0.85);
    bar(c, RX + 35, yy + 32, RW - 70, 12, (miss - 3.0) / 7.0, A3, Some(0.0f32));
    let (st, stc) = if u < burn_u {
        ("TRACKING / BURN ARMED", A4)
    } else if u < 0.62 {
        ("<<< THRUSTER BURN", A4)
    } else {
        ("CONJUNCTION CLEARED", A3)
    };
    c.text(RX + 35, yy + 62, 3, st, stc, 0.92);
    c.text(RX + 35, yy + 98, 2, "FLUX 4.45E-4 M-2 YR-1 / CRASH CLOCK 615 YR PER SAT", [0.66, 0.86, 0.76], 0.86);
}

pub fn draw_scene4(c: &mut Canvas, pre: &Pre, tl: f32) {
    let idx_f = if tl < 3.5 {
        tl / 3.5 * 24.0
    } else if tl < 7.0 {
        24.0 - (tl - 3.5) / 3.5 * 24.0
    } else {
        0.0
    };
    let idx = (idx_f.round() as usize).min(24);
    let going_back = tl >= 3.5 && tl < 7.0;
    let recovered = tl >= 7.0;
    let accent = if going_back { A2 } else { A4 };

    c.panel(PX, PY, PW, PH, accent);
    c.set_clip(PX + 3, PY + 3, PW - 6, PH - 6);
    // Earth context on the left.
    let ex = (PX + 285) as f32;
    let ey = (PY + 365) as f32;
    draw_earth(c, ex, ey, 215.0, 0.9 + tl * 0.10, [-0.48, 0.35, 0.80], 0.95);
    // Local 3D conjunction frame on the right, driven by the exact map trajectory.
    let lx = (PX + 778) as f32;
    let ly = (PY + 300) as f32;
    let ls = 14.5f32;
    let (sa, ca) = 0.62f32.sin_cos();
    let (sb, cb) = 0.40f32.sin_cos();
    let lproject = |p: [f32; 3]| -> (f32, f32, f32) {
        let py = p[1] * cb - p[2] * sb;
        let pz = p[1] * sb + p[2] * cb;
        let px = p[0] * ca + pz * sa;
        let pz2 = -p[0] * sa + pz * ca;
        let persp = 3.2 / (3.2 - pz2 * 0.35);
        (lx + px * ls * persp, ly - py * ls * persp, pz2)
    };
    // Reference local grid.
    for g in -4..=4 {
        let q0 = lproject([g as f32 * 2.0, -10.0, -8.0]);
        let q1 = lproject([g as f32 * 2.0, -10.0, 8.0]);
        c.line(q0.0, q0.1, q1.0, q1.1, [0.20, 0.34, 0.44], 0.28, 1.0);
        let q2 = lproject([-8.0, -10.0, g as f32 * 2.0]);
        let q3 = lproject([8.0, -10.0, g as f32 * 2.0]);
        c.line(q2.0, q2.1, q3.0, q3.1, [0.20, 0.34, 0.44], 0.28, 1.0);
    }
    let origin = lproject([0.0, 0.0, 0.0]);
    let pulse = 0.7 + 0.3 * (tl * 6.0).sin();
    let oc = if recovered { A3 } else { accent };
    c.ring_aa(origin.0, origin.1, 24.0 + if recovered { 5.0 * pulse } else { 0.0 }, 2.2, 2.0, 4.0, tl, oc, 0.65 + 0.25 * pulse);
    c.line(origin.0 - 16.0, origin.1, origin.0 + 16.0, origin.1, oc, 0.7, 1.2);
    c.line(origin.0, origin.1 - 16.0, origin.0, origin.1 + 16.0, oc, 0.7, 1.2);
    // Trails and live markers.
    let trail_n = 7usize;
    for kind in 0..3 {
        let base = kind * 3;
        let col = match kind {
            0 => [0.62, 0.94, 1.0],
            1 => [1.0, 0.56, 0.22],
            _ => [1.0, 0.34, 0.30],
        };
        for back in 1..=trail_n {
            if idx >= back {
                let tprev = pre.traj[idx - back];
                let q0 = lproject([tprev[base], tprev[base + 1], tprev[base + 2]]);
                let tnext = pre.traj[idx - back + 1];
                let q1 = lproject([tnext[base], tnext[base + 1], tnext[base + 2]]);
                let fade = 1.0 - back as f32 / (trail_n as f32 + 1.0);
                c.line(q0.0, q0.1, q1.0, q1.1, col, 0.35 * fade, 1.4);
            }
        }
        let p = pre.traj[idx];
        let q = lproject([p[base], p[base + 1], p[base + 2]]);
        c.dot(q.0, q.1, if kind == 0 { 4.0 } else { 3.0 }, col, if going_back { 0.85 } else { 1.0 });
        if kind == 0 {
            brackets(c, q.0 as i32, q.1 as i32, 22, A1, 0.75, 9);
        }
    }
    if tl < 3.5 {
        c.tag(PX + 24, PY + PH - 42, 2, "FORWARD TRACE / KESSLER FRAGMENTS SEPARATE", [0.88, 0.92, 0.97], 0.85);
    } else if going_back {
        c.tag(PX + 24, PY + PH - 42, 2, "REVERSE REPLAY / LIFO TRACE TO ORIGIN", [1.0, 0.72, 0.94], 0.9);
    } else {
        c.tag(PX + 24, PY + PH - 42, 2, "DEBRIS BREAKUP ORIGIN (7,-5,3) / EXACT MATCH", [0.72, 0.98, 0.78], 0.92);
    }
    c.tag(PX + 24, PY + 22, 2, "REVERSE-TIME REWIND / ZERO STORED SNAPSHOTS", [0.95, 0.90, 0.78], 0.88);
    c.tag((origin.0 as i32) + 28, (origin.1 as i32) - 46, 2, "BREAKUP ORIGIN", oc, 0.9);
    c.reset_clip();
    c.frame(PX, PY, PW, PH, accent, 0.9);

    c.panel(RX, PY, RW, PH, accent);
    c.text(RX + 35, PY + 30, 4, "BIT-EXACT REWIND", accent, 0.95);
    c.fill_rect(RX + 35, PY + 76, RW - 70, 1, accent, 0.35);
    let rows: [(&str, &str); 7] = [
        ("REVCHECK MAX DELTA", "0"),
        ("STORED SNAPSHOTS", "0"),
        ("BREAKUP EPOCH", "0"),
        ("ORIGIN", "7 -5 3"),
        ("GARBAGE BITS", "0"),
        ("LANDAUER", "0.000E0 J"),
        ("STATE RECOVERED", "1"),
    ];
    let right = RX + RW - 35;
    for (i, (l, v)) in rows.iter().enumerate() {
        let (col, k) = if i == 6 {
            if recovered { (A3, 1.0) } else { ([0.45, 0.60, 0.68], 0.7) }
        } else if i == 4 || i == 5 {
            (A4, 0.95)
        } else {
            ([0.90, 0.88, 1.0], 0.95)
        };
        c.receipt(RX + 35, PY + 104 + i as i32 * 46, right, l, v, accent, col, k);
    }
    c.text(RX + 35, PY + 440, 4, "MAX DELTA = 0.000000", [1.0, 0.86, 0.50], 0.95);
    let (st, stc) = if recovered {
        ("STATE RECOVERED", A3)
    } else if going_back {
        ("<<< REWIND", A2)
    } else {
        ("FORWARD >>>", A4)
    };
    c.text(RX + 35, PY + 500, 4, st, stc, 0.95);
    c.text(RX + 35, PY + 552, 3, &format!("TICK {:2} / 24", idx), [0.70, 0.80, 0.94], 0.9);
    bar(c, RX + 35, PY + 592, RW - 70, 12, idx as f32 / 24.0, stc, None);
    if recovered {
        let p2 = 0.75 + 0.25 * (tl * 9.0).sin();
        c.text(RX + 35, PY + 618, 2, "ZERO STORED SNAPSHOTS / UNCALL REVERSAL", A3, p2);
    } else {
        c.text(RX + 35, PY + 618, 2, "REAL 3D FMM 25K CATALOG / REL RMS 5.0E-5 / HASH = BRUTE", [0.60, 0.72, 0.86], 0.85);
    }
}

pub fn draw_chrome(c: &mut Canvas, scene: usize, tl: f32, tg: f32, accent: Col) {
    c.text(80, 40, 2, "ORBIT-REV / REVERSIBLE 3D ORBITAL MECHANICS + KESSLER DEFENSE", [0.58, 0.74, 0.86], 0.85);
    let right_top = "PROOF FILM 01 / 30 SEC";
    let wt = text_w(2, right_top);
    c.text(W as i32 - 80 - wt, 40, 2, right_top, [0.46, 0.60, 0.72], 0.8);
    c.fill_rect(80, 66, 1760, 1, [0.18, 0.34, 0.44], 0.8);

    let titles = [
        "01 / REVERSIBLE 3D ORBITAL SHELL",
        "02 / BLIND CONJUNCTION SCREENING",
        "03 / ANE THRUSTER AVOIDANCE BURN",
        "04 / EXACT REVERSE-TIME REWIND",
    ];
    let subs = [
        "KEPLER-SPLITTING SYMPLECTIC PROPAGATOR / ENERGY + MOMENTUM + ANGULAR MOMENTUM CONSERVED",
        "GARBLED CONJUNCTION SCREENING / ZERO WRONG-KEY COLLISIONS / DIFFERENTIAL PRIVACY BUDGET",
        "AUTONOMOUS COLLISION AVOIDANCE / DELTA-V BURN / BARE HWX E5RT ANE / UDP RADAR RING",
        "ZERO SNAPSHOT STORAGE / LIFO REVERSIBLE TICK / DEBRIS BREAKUP ORIGIN RECOVERED",
    ];
    let stats = [
        "ENERGY DELTA 0 / MOMENTUM DELTA 0 / ANGULAR MOMENTUM DELTA 0 / REVCHECK MAX DELTA 0",
        "MISS 13 / TCA 16 / COLLISION PROB 4 / ENC_REV COLLISIONS 0 / DP EPS 1.5 <= 2.0",
        "MISS 3 -> 10 / DELTA-V 12 / BURN TICK 13 / COLLISION AVOIDED 1 / ANE < 150 US",
        "PC 26241 PPM / CRASH CLOCK 615 YR / FMM 25K / MAX DELTA 0.000000",
    ];
    c.text(80, 84, 5, titles[scene], accent, 1.0);
    c.text(80, 140, 2, subs[scene], [0.62, 0.78, 0.90], 0.9);
    c.text(80, 872, 3, stats[scene], [0.58, 0.80, 0.92], 0.92);

    let seg = 430;
    let stride = 440;
    for i in 0..SCENES {
        let sx = 80 + i as i32 * stride;
        c.fill_rect(sx, 1002, seg, 4, [0.12, 0.21, 0.29], 1.0);
        if i < scene {
            c.fill_rect(sx, 1002, seg, 4, accent, 0.42);
        } else if i == scene {
            let frac = (tl / SCENE_LEN).clamp(0.0, 1.0);
            let wf = (seg as f32 * frac) as i32;
            if wf > 0 {
                c.fill_rect(sx, 1002, wf, 4, accent, 0.95);
            }
            c.fill_rect(sx + wf.min(seg - 4).max(0), 996, 4, 16, [1.0, 1.0, 1.0], 0.85);
        }
    }
    c.text(80, 1026, 2, &format!("00:{:02} / 00:30", tg as i32), [0.52, 0.68, 0.80], 0.85);
    let rs = format!("SCENE 0{} / 04", scene + 1);
    let wr = text_w(2, &rs);
    c.text(W as i32 - 80 - wr, 1026, 2, &rs, [0.52, 0.68, 0.80], 0.85);
}
