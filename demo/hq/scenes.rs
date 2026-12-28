// ORBIT-REV HQ demo: cinematic scene drawing.
use crate::gfx::*;

fn panel_header(c: &mut Canvas, pre: &Pre, x: f32, y: f32, w: f32, title: &str, sub: &str, accent: Col) {
    c.add_rect(x + 30.0, y + 32.0, 4.0, 30.0, accent, 1.0);
    c.text(x + 48.0, y + 50.0, 26.0, &pre.f_display, title, 0.9, WHITE, 0.98, Align::Left);
    c.text(x + 48.0, y + 78.0, 10.5, &pre.f_medium, sub, 1.2, MUTED, 0.92, Align::Left);
    c.add_rect(x + 30.0, y + 98.0, w - 60.0, 0.8, accent, 0.30);
}

struct RowSpec<'a> {
    label: &'a str,
    value: &'a str,
    vcol: Col,
    vk: f32,
}

fn receipt_row(
    c: &mut Canvas,
    pre: &Pre,
    x: f32,
    right: f32,
    y: f32,
    tl: f32,
    reveal: f32,
    row: &RowSpec,
    accent: Col,
) {
    let p = ease_out_cubic(((tl - reveal) / 0.40).max(0.0));
    if p <= 0.001 {
        return;
    }
    let alpha = p.min(1.0);
    let slide = (1.0 - p) * -12.0;
    // Accent marker.
    c.rrect(x + slide, y + 11.0, 7.0, 7.0, 2.0, accent, 0.95 * alpha);
    c.text(x + 24.0 + slide, y + 20.0, 11.5, &pre.f_medium, row.label, 1.1, [0.62, 0.74, 0.87], 0.95 * alpha, Align::Left);
    c.text(right + slide, y + 20.5, 15.0, &pre.f_mono, row.value, 0.6, row.vcol, row.vk * alpha, Align::Right);
    c.add_rect(x, y + 42.0, right - x, 0.7, accent, 0.14 * alpha);
}

fn bar(c: &mut Canvas, x: f32, y: f32, w: f32, h: f32, frac: f32, accent: Col, marker: Option<f32>) {
    c.rrect(x, y, w, h, h * 0.5, [0.07, 0.11, 0.16], 0.92);
    c.rrect_stroke(x, y, w, h, h * 0.5, 0.8, [0.35, 0.48, 0.60], 0.30);
    let fw = (w * clamp01(frac)).max(0.0);
    if fw > 0.5 {
        c.rrect(x, y, fw.max(h), h, h * 0.5, accent, 0.82);
        c.rrect(x, y, fw.max(h), h * 0.45, h * 0.25, lerp3(accent, [1.0, 1.0, 1.0], 0.35), 0.35);
    }
    if let Some(t) = marker {
        let mx = x + w * clamp01(t);
        c.add_rect(mx - 1.0, y - 4.0, 2.0, h + 8.0, [1.0, 1.0, 1.0], 0.85);
    }
}
fn draw_stars(c: &mut Canvas, pre: &Pre, t: f32) {
    for s in &pre.stars {
        let tw = 0.62 + 0.38 * (t * s.speed + s.phase).sin();
        let col = match s.tint {
            0 => [0.72, 0.86, 1.0],
            1 => [1.0, 0.90, 0.78],
            _ => [0.86, 0.80, 1.0],
        };
        c.glow(s.x, s.y, s.rad * 3.8, col, s.bright * tw * 0.55);
    }
}

fn legend(c: &mut Canvas, pre: &Pre, x: f32, y: f32, col: Col, label: &str, alpha: f32) {
    let w = pre.f_mono.width(9.5, label, 0.8);
    c.text(x - w, y, 9.5, &pre.f_mono, label, 0.8, MUTED, 0.85 * alpha, Align::Left);
    c.glow(x - w - 14.0, y - 4.0, 7.0, col, 0.55 * alpha);
    c.rrect(x - w - 17.0, y - 7.0, 5.0, 5.0, 1.2, col, 0.95 * alpha);
}

// ------------------------------------------------------------ scene 1

pub fn draw_scene1(c: &mut Canvas, pre: &Pre, tl: f32) {
    let accent = A1;
    let cx = PX + PW * 0.5;
    let cy = PY + PH * 0.535;
    let sc = 172.0 + 7.0 * (tl * 0.32).sin();
    let vr = 0.22 + tl * 0.060;
    let vt = 0.42 + 0.03 * (tl * 0.28).sin();
    let earth_r = sc * 0.90;

    c.panel(PX, PY, PW, PH, accent);
    c.set_clip(PX + 2.0, PY + 2.0, PW - 4.0, PH - 4.0);
    // Soft accent wash inside viewport.
    c.glow(cx, cy, 520.0, [0.06, 0.20, 0.36], 0.16);

    let rings = [
        (1.36f32, 0.52f32, 0.15f32, A1, 0.50f32),
        (1.52, 0.90, 1.10, [0.42, 0.62, 1.0], 0.38),
        (1.68, 0.58, 2.10, [0.30, 0.88, 0.84], 0.32),
    ];
    for &(r, inc, raan, col, k) in &rings {
        draw_orbit_ring(c, r, inc, raan, vr, vt, cx, cy, sc, col, k, 150, false);
    }

    // Project objects, split into behind / in front of the Earth.
    let mut back: Vec<(f32, f32, f32, u8, f32)> = Vec::new();
    let mut front: Vec<(f32, f32, f32, u8, f32)> = Vec::new();
    for (i, o) in pre.objects.iter().enumerate() {
        let p = o.pos(tl + 4.0);
        let q = project_view(p, vr, vt, cx, cy, sc);
        let dx = q.0 - cx;
        let dy = q.1 - cy;
        let inside = dx * dx + dy * dy < earth_r * earth_r * 0.94;
        if inside && q.2 < 0.0 {
            continue;
        }
        let rad = if o.kind == 0 { 1.85 } else { 1.05 };
        let kind = if i == 0 { 2 } else { o.kind };
        if q.2 < 0.0 {
            back.push((q.0, q.1, rad, kind, o.bright));
        } else {
            front.push((q.0, q.1, rad, kind, o.bright));
        }
    }
    for &(x, y, rad, kind, bri) in &back {
        let depth = 0.40 + 0.25 * clamp01((y - PY) / PH);
        match kind {
            0 => c.dot(x, y, rad, [0.55, 0.90, 1.0], 0.62 * depth * bri),
            1 => c.dot(x, y, rad, [1.0, 0.58, 0.26], 0.55 * depth * bri),
            _ => c.dot(x, y, rad * 1.2, [1.0, 1.0, 1.0], 0.90),
        }
    }
    // Earth.
    c.draw_earth(cx, cy, earth_r, 0.40 + tl * 0.15, [-0.46, 0.34, 0.82], 1.0, 0.409);
    // Front orbit arcs over the Earth.
    for &(r, inc, raan, col, k) in &rings {
        draw_orbit_ring(c, r, inc, raan, vr, vt, cx, cy, sc, col, k, 150, true);
    }
    for &(x, y, rad, kind, bri) in &front {
        match kind {
            0 => c.dot(x, y, rad, [0.62, 0.94, 1.0], 0.98 * bri),
            1 => c.dot(x, y, rad, [1.0, 0.58, 0.26], 0.85 * bri),
            _ => c.dot(x, y, rad * 1.25, [1.0, 1.0, 1.0], 1.0),
        }
    }
    // Tracked-object marker (objects[0] with fixed seed trajectory).
    let target = pre.objects[0].pos(tl + 4.0);
    let q = project_view(target, vr, vt, cx, cy, sc);
    if q.0 > PX + 40.0 && q.0 < PX + PW - 120.0 && q.1 > PY + 90.0 && q.1 < PY + PH - 90.0 {
        let pr = 0.75 + 0.25 * pulse(tl, 0.8);
        c.brackets(q.0, q.1, 24.0, A4, 0.85 * pr, 11.0, 1.6);
        let lx = q.0 + 34.0;
        let ly = q.1 - 44.0;
        c.line(q.0 + 16.0, q.1 - 14.0, lx - 4.0, ly + 8.0, A4, 0.45, 1.0);
        c.tag(lx, ly + 10.0, 10.0, &pre.f_mono, "TRACKED SAT / LEO 550 KM", A4, 0.92);
    }

    c.tag(PX + 26.0, PY + 34.0, 10.0, &pre.f_mono, "3D EARTH / 72-SHELL KESSLER MODEL / DEBRIS CLOUD SCHEMATIC", [0.72, 0.90, 1.0], 0.90);
    legend(c, pre, PX + PW - 26.0, PY + 34.0, [0.62, 0.94, 1.0], "SATELLITE", 1.0);
    legend(c, pre, PX + PW - 26.0, PY + 54.0, [1.0, 0.58, 0.26], "DEBRIS", 1.0);
    c.tag(PX + 26.0, PY + PH - 28.0, 10.0, &pre.f_mono, "14,577 CATALOG OBJECTS / 72 MASTER-8 SHELLS / 73 LOCAL MISSING-RCS DEBRIS", [0.94, 0.84, 0.62], 0.88);
    c.reset_clip();
    c.rrect_stroke(PX, PY, PW, PH, 16.0, 1.0, accent, 0.45);

    // Right panel.
    c.panel(RX, PY, RW, PH, accent);
    panel_header(c, pre, RX, PY, RW, "KESSLER CASCADE MODEL", "72-SHELL NONLINEAR QUADRATIC TRANSPORT / TIGHTENED INTERVALS", accent);
    let rows = [
        RowSpec { label: "CATALOG OBJECTS", value: "14,577", vcol: [0.76, 0.95, 1.0], vk: 0.95 },
        RowSpec { label: "MASTER-8 SHELLS", value: "72", vcol: [0.76, 0.95, 1.0], vk: 0.95 },
        RowSpec { label: "PAYLOAD d_eq MEDIAN", value: "9.046 M", vcol: [0.76, 0.95, 1.0], vk: 0.95 },
        RowSpec { label: "MISSING-RCS DEBRIS", value: "73 LOCAL / 0 GLOBAL", vcol: [0.76, 0.95, 1.0], vk: 0.95 },
        RowSpec { label: "YIELD [1993, 3000]", value: "OBS LB / CAP UB", vcol: [0.76, 0.95, 1.0], vk: 0.95 },
        RowSpec { label: "NONLINEAR COLLAPSE", value: "1-3 YEARS", vcol: A4, vk: 0.98 },
        RowSpec { label: "TANGENT RHO", value: "7.216-19.963", vcol: A4, vk: 0.98 },
        RowSpec { label: "PRINCIPAL BLOCK", value: "EXACT DYADIC", vcol: A4, vk: 0.98 },
        RowSpec { label: "RCS SCENARIO", value: "386-1444 YR", vcol: [0.76, 0.95, 1.0], vk: 0.95 },
    ];
    let x = RX + 36.0;
    let right = RX + RW - 36.0;
    for (i, row) in rows.iter().enumerate() {
        receipt_row(c, pre, x, right, PY + 110.0 + i as f32 * 47.0, tl, 0.40 + i as f32 * 0.26, row, accent);
    }
    // Collapse bracket strip.
    let yy = PY + 552.0;
    c.text(x, yy + 16.0, 10.5, &pre.f_medium, "COLLAPSE BRACKET", 1.2, MUTED, 0.9, Align::Left);
    c.text(right, yy + 18.0, 20.0, &pre.f_mono, "[1, 3] YR", 1.0, A4, 0.97, Align::Right);
    // Collapse timeline box.
    let gy = yy + 32.0;
    let gh = 46.0;
    c.rrect(x, gy, right - x, gh, 6.0, [0.03, 0.06, 0.09], 0.75);
    c.add_rect(x + 4.0, gy + gh * 0.5, right - x - 8.0, 0.8, [0.30, 0.45, 0.58], 0.35);
    let mid = gy + gh * 0.5;
    c.add_rect(x + 6.0, mid - 1.0, right - x - 12.0, 2.0, accent, 0.80);
    let hx = x + 8.0 + (right - x - 16.0) * clamp01(tl / 7.6);
    c.dot(hx, mid, 2.6, accent, 0.95);
    c.text(x, gy + gh + 16.0, 9.0, &pre.f_mono, "MONOTONE ENDPOINT ITERATION / GROWTH CERTIFIED / 10X THRESHOLD", 0.6, [0.55, 0.72, 0.84], 0.88, Align::Left);
    // Footer chip.
    let chip_y = gy + gh + 28.0;
    c.rrect(x, chip_y, right - x, 26.0, 7.0, mulc(accent, 0.10), 0.85);
    c.rrect_stroke(x, chip_y, right - x, 26.0, 7.0, 0.8, accent, 0.35);
    c.text(x + 12.0, chip_y + 17.5, 8.5, &pre.f_mono, "CROSS-SECTION 0.005595..272.529 M2 / TRUE TANGENT JACOBIAN AT N0", 0.4, [0.80, 0.93, 1.0], 0.92, Align::Left);

    // Bottom stat line.
    c.text(64.0, 900.0, 11.0, &pre.f_mono, "KESSLER MAIN MODEL / 14,577 OBJECTS / 72 SHELLS / PAYLOAD d_eq MEDIAN 9.046 M / MISSING-RCS 73 LOCAL", 0.5, [0.58, 0.80, 0.92], 0.88, Align::Left);
    c.text(64.0, 926.0, 10.0, &pre.f_mono, "PROJECTED-AREA BOX d_eq / SHELL-LOCAL BOUNDS / YIELD [1993, 3000] / COLLAPSE [1, 3] YR / TANGENT RHO [7.216, 19.963]", 0.4, DIM, 0.95, Align::Left);
}

// ------------------------------------------------------------ scene 2

fn draw_conjunction_scene(
    c: &mut Canvas,
    pre: &Pre,
    tl: f32,
    accent: Col,
    sat_ph: f32,
    deb_ph: f32,
    sat: ([f32; 3], [f32; 3]),
    burn_u: Option<f32>,
    u: f32,
    vr: f32,
    vt: f32,
    cx: f32,
    cy: f32,
    sc: f32,
    sat_ring: Option<(Col, f32)>,
) -> ((f32, f32, f32), (f32, f32, f32), (f32, f32, f32)) {
    let inc_a = 0.55f32;
    let inc_b = -0.55f32;
    let r_orbit = 1.52f32;
    draw_orbit_ring(c, r_orbit, inc_a, 0.0, vr, vt, cx, cy, sc, A1, 0.46, 170, false);
    draw_orbit_ring(c, r_orbit, inc_b, 0.0, vr, vt, cx, cy, sc, A4, 0.46, 170, false);
    if let Some((col, k)) = sat_ring {
        if k > 0.01 {
            draw_orbit_ring(c, r_orbit + 0.26, inc_a + 0.20, 0.0, vr, vt, cx, cy, sc, col, k, 170, false);
        }
    }
    c.draw_earth(cx, cy, sc * 0.90, 0.60 + tl * 0.12, [-0.46, 0.34, 0.82], 1.0, 0.409);
    draw_orbit_ring(c, r_orbit, inc_a, 0.0, vr, vt, cx, cy, sc, A1, 0.30, 170, true);
    draw_orbit_ring(c, r_orbit, inc_b, 0.0, vr, vt, cx, cy, sc, A4, 0.30, 170, true);
    if let Some((col, k)) = sat_ring {
        if k > 0.01 {
            draw_orbit_ring(c, r_orbit + 0.26, inc_a + 0.20, 0.0, vr, vt, cx, cy, sc, col, k * 0.7, 170, true);
        }
    }
    // Crossing point reticle.
    let cross = orbit_pos(r_orbit, inc_a, 0.0, 0.0);
    let qc = project_view(cross, vr, vt, cx, cy, sc);
    // Swarm of fragments trailing operator B.
    for k in 0..12 {
        let fk = k as f32;
        let p = orbit_pos(
            r_orbit + (fk * 1.7).sin() * 0.035,
            inc_b + (fk * 0.9).cos() * 0.03,
            0.0,
            deb_ph + (fk - 5.5) * 0.010,
        );
        let q = project_view(p, vr, vt, cx, cy, sc);
        c.dot(q.0, q.1, 1.5, [1.0, 0.58, 0.26], 0.80);
    }
    let qs = project_view(sat.0, vr, vt, cx, cy, sc);
    let qd = project_view(sat.1, vr, vt, cx, cy, sc);
    // Trails.
    let p_trail = |p0: [f32; 3]| project_view(p0, vr, vt, cx, cy, sc);
    let sat_tail = orbit_pos(1.52, inc_a, 0.0, sat_ph - 0.06);
    let deb_tail = orbit_pos(1.52, inc_b, 0.0, deb_ph + 0.06);
    let qst = p_trail(sat_tail);
    let qdt = p_trail(deb_tail);
    c.line(qst.0, qst.1, qs.0, qs.1, [0.62, 0.94, 1.0], 0.55, 1.6);
    c.line(qdt.0, qdt.1, qd.0, qd.1, [1.0, 0.58, 0.26], 0.50, 1.6);
    (qs, qd, qc)
}

pub fn draw_scene2(c: &mut Canvas, pre: &Pre, tl: f32) {
    let accent = A2;
    let cx = PX + PW * 0.5;
    let cy = PY + PH * 0.535;
    let sc = 166.0 + 5.0 * (tl * 0.30).sin();
    let vr = 0.40 + tl * 0.030;
    let vt = 0.52;
    let u = ease_in_out(tl / 8.5);
    let tt = tl / 8.5;
    let r_orbit = 1.52f32;
    let sat_ph = -0.58 + 1.16 * tt;
    let deb_ph = 0.50 - 1.00 * tt;
    let sat = orbit_pos(r_orbit, 0.55, 0.0, sat_ph);
    let deb = orbit_pos(r_orbit, -0.55, 0.0, deb_ph);

    c.panel(PX, PY, PW, PH, accent);
    c.set_clip(PX + 2.0, PY + 2.0, PW - 4.0, PH - 4.0);
    c.glow(cx, cy, 520.0, [0.22, 0.10, 0.34], 0.16);

    let (qs, qd, qc) = draw_conjunction_scene(c, pre, tl, accent, sat_ph, deb_ph, (sat, deb), None, u, vr, vt, cx, cy, sc, None);
    // Encrypted link between the two sealed operators.
    let dx = qd.0 - qs.0;
    let dy = qd.1 - qs.1;
    let len = (dx * dx + dy * dy).sqrt().max(0.001);
    let n_dash = (len / 16.0) as i32;
    for i in 0..n_dash {
        if i % 2 == 0 {
            let t0 = i as f32 / n_dash as f32;
            let t1 = (i as f32 + 0.6) / n_dash as f32;
            c.line_a(qs.0 + dx * t0, qs.1 + dy * t0, qs.0 + dx * t1, qs.1 + dy * t1, [0.66, 0.50, 0.96], 0.55, 1.0);
        }
    }
    let mx = (qs.0 + qd.0) * 0.5;
    let my = (qs.1 + qd.1) * 0.5;
    c.rrect(mx - 11.0, my - 4.0, 22.0, 18.0, 4.0, [0.10, 0.07, 0.18], 0.90);
    c.rrect_stroke(mx - 11.0, my - 4.0, 22.0, 18.0, 4.0, 1.0, [0.78, 0.62, 1.0], 0.70);
    c.ring(mx, my - 4.0, 6.0, 1.4, [0.78, 0.62, 1.0], 0.70);
    c.dot(mx, my + 5.0, 1.9, [0.84, 0.70, 1.0], 0.85);

    // Operator markers and tags.
    c.dot(qs.0, qs.1, 4.0, [0.62, 0.94, 1.0], 1.0);
    c.dot(qd.0, qd.1, 3.4, [1.0, 0.58, 0.26], 1.0);
    c.brackets(qs.0, qs.1, 25.0, A1, 0.80, 11.0, 1.5);
    c.brackets(qd.0, qd.1, 30.0, A4, 0.62, 11.0, 1.5);
    let ax = (qs.0 - 232.0).max(PX + 30.0);
    let ay = (qs.1 - 84.0).max(PY + 70.0);
    c.line(qs.0 - 8.0, qs.1 - 10.0, ax + pre.f_mono.width(10.0, "OPERATOR A / SEALED", 0.0) + 4.0, ay + 8.0, A1, 0.32, 0.9);
    c.tag(ax, ay, 10.0, &pre.f_mono, "OPERATOR A / SEALED", A1, 0.92);
    let bx = (qd.0 + 44.0).min(PX + PW - 240.0);
    let by = (qd.1 + 86.0).min(PY + PH - 60.0);
    c.line(qd.0 + 8.0, qd.1 + 10.0, bx - 4.0, by - 12.0, A4, 0.32, 0.9);
    c.tag(bx, by, 10.0, &pre.f_mono, "OPERATOR B / SEALED", A4, 0.92);

    // Collision reticle at the crossing point.
    let lock = smoothstep(0.42, 0.58, u);
    if lock > 0.01 {
        let pr = 0.65 + 0.35 * pulse(tl, 2.2);
        c.ring(qc.0, qc.1, 36.0, 2.2, ARED, 0.80 * lock * pr);
        c.ring(qc.0, qc.1, 52.0 + 6.0 * pulse(tl, 1.1), 1.1, ARED, 0.45 * lock);
        c.line(qc.0 - 46.0, qc.1, qc.0 - 20.0, qc.1, ARED, 0.7 * lock, 1.3);
        c.line(qc.0 + 20.0, qc.1, qc.0 + 46.0, qc.1, ARED, 0.7 * lock, 1.3);
        c.line(qc.0, qc.1 - 46.0, qc.0, qc.1 - 20.0, ARED, 0.7 * lock, 1.3);
        c.line(qc.0, qc.1 + 20.0, qc.0, qc.1 + 46.0, ARED, 0.7 * lock, 1.3);
        let tw = pre.f_mono.width(10.0, "TCA TICK 24 / PREDICTED MISS 3", 0.6);
        let tx = (PX + PW - 30.0 - tw).max(PX + 24.0);
        let ty = (qc.1 + 92.0).min(PY + PH - 64.0);
        c.tag(tx, ty, 10.0, &pre.f_mono, "TCA TICK 24 / PREDICTED MISS 3", [1.0, 0.62, 0.56], 0.92 * lock);
    }

    c.tag(PX + 26.0, PY + 34.0, 10.0, &pre.f_mono, "CROSSING ORBITS / ENCRYPTED CONJUNCTION SCREEN", [0.90, 0.80, 1.0], 0.90);
    legend(c, pre, PX + PW - 26.0, PY + 34.0, [0.62, 0.94, 1.0], "OPERATOR A", 1.0);
    legend(c, pre, PX + PW - 26.0, PY + 54.0, [1.0, 0.58, 0.26], "OPERATOR B", 1.0);
    c.tag(PX + 26.0, PY + PH - 28.0, 10.0, &pre.f_mono, "ENCRYPTED LINK / SEALED LABELS / ZERO WRONG-KEY COLLISIONS", [0.82, 0.74, 0.96], 0.88);
    c.reset_clip();
    c.rrect_stroke(PX, PY, PW, PH, 16.0, 1.0, accent, 0.45);

    // Right panel.
    c.panel(RX, PY, RW, PH, accent);
    panel_header(c, pre, RX, PY, RW, "BLIND CONJUNCTION", "ENC_REV SCREENING / DIFFERENTIAL PRIVACY AUDITED", accent);
    let rows = [
        RowSpec { label: "FUNCTION", value: "CONJUNCTION_EVAL", vcol: [0.96, 0.88, 1.0], vk: 0.95 },
        RowSpec { label: "MISS DISTANCE", value: "13", vcol: [0.96, 0.88, 1.0], vk: 0.95 },
        RowSpec { label: "TCA", value: "16", vcol: [0.78, 0.94, 1.0], vk: 0.95 },
        RowSpec { label: "COLLISION PROB", value: "4", vcol: [0.78, 0.94, 1.0], vk: 0.95 },
        RowSpec { label: "OPERATOR A LABEL", value: "60", vcol: [0.96, 0.88, 1.0], vk: 0.95 },
        RowSpec { label: "OPERATOR B LABEL", value: "14", vcol: [0.96, 0.88, 1.0], vk: 0.95 },
        RowSpec { label: "ENC_REV COLLISIONS", value: "0", vcol: A4, vk: 0.98 },
        RowSpec { label: "DP COMPOSED EPS", value: "1.5", vcol: [0.78, 0.94, 1.0], vk: 0.95 },
        RowSpec { label: "DP BUDGET EPS", value: "2.0", vcol: [0.78, 0.94, 1.0], vk: 0.95 },
    ];
    let x = RX + 36.0;
    let right = RX + RW - 36.0;
    for (i, row) in rows.iter().enumerate() {
        receipt_row(c, pre, x, right, PY + 110.0 + i as f32 * 47.0, tl, 0.40 + i as f32 * 0.26, row, accent);
    }
    let yy = PY + 552.0;
    let risk = 4.0 + 18.0 * smoothstep(0.25, 0.85, tt);
    c.text(x, yy + 16.0, 10.5, &pre.f_medium, "COLLISION RISK", 1.2, MUTED, 0.9, Align::Left);
    let rcol = lerp3([0.45, 0.95, 0.65], ARED, smoothstep(6.0, 20.0, risk));
    c.text(right, yy + 18.0, 17.0, &pre.f_mono, &format!("{:.0}%", risk), 0.8, rcol, 0.98, Align::Right);
    bar(c, x, yy + 30.0, right - x, 12.0, (risk - 4.0) / 22.0, rcol, None);
    c.text(x, yy + 64.0, 10.0, &pre.f_mono, "TCA TICK 24 / MISS PREDICTED 3 / ENC_REV COLLISIONS 0", 0.5, [1.0, 0.76, 0.62], 0.90, Align::Left);
    let chip_y = yy + 78.0;
    c.rrect(x, chip_y, right - x, 26.0, 7.0, mulc(accent, 0.10), 0.85);
    c.rrect_stroke(x, chip_y, right - x, 26.0, 7.0, 0.8, accent, 0.35);
    c.text(x + 12.0, chip_y + 17.5, 9.0, &pre.f_mono, "FULL FOSTER-ESTES P_c 26241 PPM / NASA CDM 159.6 VS 160.1 PPM / 31 FIELDS", 0.4, [0.86, 0.80, 1.0], 0.92, Align::Left);

    c.text(64.0, 900.0, 11.0, &pre.f_mono, "COMPOSED EPS 1.5 <= BUDGET 2.0 / WRONG-KEY COLLISIONS 0 / OVER-BUDGET FAILS CLOSED", 0.6, [0.74, 0.62, 0.94], 0.88, Align::Left);
    c.text(64.0, 926.0, 10.0, &pre.f_mono, "RECORDED EISCAT RADAR RMS 2.679 M / KRAWCZYK 0.5743 / RECORDED LAGEOS-1 SLR 179 PTS / 236 SEG / CONTRACTION 1.567E-4", 0.4, DIM, 0.95, Align::Left);
}

// ------------------------------------------------------------ scene 3

pub fn draw_scene3(c: &mut Canvas, pre: &Pre, tl: f32) {
    let accent = A3;
    let cx = PX + PW * 0.5;
    let cy = PY + PH * 0.535;
    let sc = 166.0 + 5.0 * (tl * 0.30).sin();
    let vr = 0.36 + tl * 0.032;
    let vt = 0.52;
    let u = tl / 8.5;
    let burn_u = 0.38f32;
    let burn_t = burn_u * 8.5;
    let tt = u;
    let r_orbit = 1.52f32;
    let dv = smoothstep(burn_u, burn_u + 0.10, u);
    let sat_r = r_orbit + 0.26 * dv;
    let sat_inc = 0.55 + 0.20 * dv;
    // The satellite follows its original orbit until the burn, then the new one.
    let mut sat_ph = -0.72 + 1.44 * tt;
    // Debris decelerates on its own track.
    let deb_ph = 0.55 - 1.00 * tt;
    if u < burn_u {
        sat_ph = -0.72 + 1.44 * tt;
    } else {
        // Keep continuous position at the burn epoch.
        let ph_burn = -0.72 + 1.44 * burn_u;
        sat_ph = ph_burn + (tt - burn_u) * 1.44;
    }
    let sat = orbit_pos(if u < burn_u { r_orbit } else { sat_r }, if u < burn_u { 0.55 } else { sat_inc }, 0.0, sat_ph);
    let deb = orbit_pos(r_orbit, -0.55, 0.0, deb_ph);

    c.panel(PX, PY, PW, PH, accent);
    c.set_clip(PX + 2.0, PY + 2.0, PW - 4.0, PH - 4.0);
    c.glow(cx, cy, 520.0, [0.08, 0.28, 0.18], 0.16);

    let sat_ring = if u >= burn_u {
        Some((A3, 0.50 * smoothstep(burn_u, burn_u + 0.16, u)))
    } else {
        Some((A3, 0.12))
    };
    let (qs, qd, qc) = draw_conjunction_scene(c, pre, tl, accent, sat_ph, deb_ph, (sat, deb), Some(burn_u), u, vr, vt, cx, cy, sc, sat_ring);

    // Planned burn epoch marker.
    let burn_ph = -0.72 + 1.44 * burn_u;
    let burn_p = orbit_pos(r_orbit, 0.55, 0.0, burn_ph);
    let qb = project_view(burn_p, vr, vt, cx, cy, sc);
    if u < 0.60 {
        let fk = (1.0 - smoothstep(0.40, 0.60, u)).max(0.22);
        c.brackets(qb.0, qb.1, 21.0, A4, 0.80 * fk, 10.0, 1.4);
        if u < burn_u {
            c.line(qb.0, qb.1, qs.0, qs.1, A3, 0.35, 1.0);
            c.tag(qb.0 - 150.0, qb.1 + 58.0, 9.5, &pre.f_mono, "BURN EPOCH / TICK 13 / DV 12", A4, 0.86 * fk);
        }
    }
    // Collision point ring: red while risky, green when cleared.
    let coll_k = 1.0 - smoothstep(0.62, 0.78, u);
    if coll_k > 0.01 {
        let cleared = u > burn_u + 0.10;
        let rc = if cleared { A3 } else { ARED };
        let pr = 0.65 + 0.35 * pulse(tl, 2.2);
        c.ring(qc.0, qc.1, 34.0, 2.2, rc, 0.80 * coll_k * pr);
        c.ring(qc.0, qc.1, 48.0, 1.1, rc, 0.40 * coll_k);
        c.line(qc.0 - 44.0, qc.1, qc.0 - 18.0, qc.1, rc, 0.7 * coll_k, 1.2);
        c.line(qc.0 + 18.0, qc.1, qc.0 + 44.0, qc.1, rc, 0.7 * coll_k, 1.2);
        c.line(qc.0, qc.1 - 44.0, qc.0, qc.1 - 18.0, rc, 0.7 * coll_k, 1.2);
        c.line(qc.0, qc.1 + 18.0, qc.0, qc.1 + 44.0, rc, 0.7 * coll_k, 1.2);
    }
    // Thruster burn flare.
    if u > burn_u - 0.015 && u < burn_u + 0.15 {
        let f = clamp01((u - (burn_u - 0.015)) / 0.165);
        let n = 3.0;
        for i in 0..3 {
            let fi = clamp01(f * n - i as f32 * 0.55);
            if fi > 0.0 && fi < 1.0 {
                let rad = 16.0 + 96.0 * fi;
                c.ring(qb.0, qb.1, rad, 4.2 - 2.8 * fi, [1.0, 0.88, 0.42], 0.85 * (1.0 - fi));
            }
        }
        c.glow(qb.0, qb.1, 70.0 + 40.0 * (1.0 - f), [1.0, 0.72, 0.30], 0.95 * (1.0 - f * 0.55));
        c.dot(qb.0, qb.1, 4.0, [1.0, 0.94, 0.72], 1.0);
        // Radial thrust sparks.
        for k in 0..8 {
            let a = k as f32 / 8.0 * std::f32::consts::TAU + 0.4;
            let r0 = 12.0 + 55.0 * f;
            let r1 = r0 + 16.0 * (1.0 - f);
            c.line(qb.0 + a.cos() * r0, qb.1 + a.sin() * r0, qb.0 + a.cos() * r1, qb.1 + a.sin() * r1, [1.0, 0.86, 0.48], 0.75 * (1.0 - f), 1.4);
        }
        let la = (1.0 - smoothstep(burn_u + 0.08, burn_u + 0.20, u)).max(0.35);
        c.tag((qb.0 - 170.0).max(PX + 26.0), (qb.1 - 64.0).max(PY + 72.0), 10.0, &pre.f_mono, "AUTONOMOUS BURN / TICK 13 / DELTA-V 12", A4, 0.94 * la);
    }
    // Object markers.
    c.dot(qs.0, qs.1, 4.0, [0.62, 0.94, 1.0], 1.0);
    c.dot(qd.0, qd.1, 3.2, [1.0, 0.58, 0.26], 1.0);
    c.brackets(qs.0, qs.1, 25.0, A1, 0.80, 11.0, 1.5);
    if u > 0.68 {
        let a = smoothstep(0.68, 0.78, u);
        c.tag(PX + 26.0, PY + PH - 28.0, 10.0, &pre.f_mono, "DEBRIS PASSES CLEAR / MISS 3 -> 10 / COLLISION AVOIDED", [0.72, 0.98, 0.78], 0.94 * a);
    } else {
        c.tag(PX + 26.0, PY + PH - 28.0, 10.0, &pre.f_mono, "DEBRIS CLUSTER / PREDICTED MISS 3 / BURN WINDOW OPEN", [0.94, 0.84, 0.62], 0.88);
    }
    c.tag(PX + 26.0, PY + 34.0, 10.0, &pre.f_mono, "ANE THRUSTER AVOIDANCE / DEBRIS CONJUNCTION", [0.78, 0.96, 0.86], 0.90);
    legend(c, pre, PX + PW - 26.0, PY + 34.0, A3, "AVOIDANCE ORBIT", 1.0);
    c.reset_clip();
    c.rrect_stroke(PX, PY, PW, PH, 16.0, 1.0, accent, 0.45);

    // Right panel.
    c.panel(RX, PY, RW, PH, accent);
    panel_header(c, pre, RX, PY, RW, "ANE AVOIDANCE BURN", "BARE APPLE NEURAL ENGINE / AUTONOMOUS DELTA-V", accent);
    let miss = 3.0 + 7.0 * smoothstep(burn_u, burn_u + 0.24, u);
    let miss_s = format!("{:.1}", miss);
    let rows = [
        RowSpec { label: "CONJUNCTION PREDICTED", value: "1", vcol: A4, vk: 0.98 },
        RowSpec { label: "MISS NO BURN", value: "3", vcol: [0.84, 1.0, 0.92], vk: 0.95 },
        RowSpec { label: "BURN TICK", value: "13", vcol: [0.84, 1.0, 0.92], vk: 0.95 },
        RowSpec { label: "DELTA-V BURN", value: "12", vcol: [0.84, 1.0, 0.92], vk: 0.95 },
        RowSpec { label: "MISS AFTER BURN", value: &miss_s, vcol: A4, vk: 0.98 },
        RowSpec { label: "COLLISION AVOIDED", value: "1", vcol: A4, vk: 0.98 },
        RowSpec { label: "RECORDED RADAR FIT", value: "16 OBS / 2.679 M", vcol: [0.84, 1.0, 0.92], vk: 0.95 },
        RowSpec { label: "CONSTELLATION", value: "1024", vcol: [0.84, 1.0, 0.92], vk: 0.95 },
        RowSpec { label: "MESH SEAM DELTA", value: "0", vcol: [0.78, 0.94, 1.0], vk: 0.95 },
    ];
    let x = RX + 36.0;
    let right = RX + RW - 36.0;
    for (i, row) in rows.iter().enumerate() {
        receipt_row(c, pre, x, right, PY + 110.0 + i as f32 * 47.0, tl, 0.40 + i as f32 * 0.26, row, accent);
    }
    let yy = PY + 552.0;
    c.text(x, yy + 16.0, 10.5, &pre.f_medium, "MISS DISTANCE / NO-BURN 3 TO SAFE 10", 1.2, MUTED, 0.9, Align::Left);
    c.text(right, yy + 18.0, 17.0, &pre.f_mono, &format!("{:.1}", miss), 0.8, if miss > 8.0 { A3 } else { A4 }, 0.98, Align::Right);
    bar(c, x, yy + 30.0, right - x, 12.0, (miss - 3.0) / 7.0, lerp3(A4, A3, smoothstep(burn_u, burn_u + 0.24, u)), None);
    let (st, stc) = if u < burn_u {
        ("TRACKING / BURN ARMED", A4)
    } else if u < 0.68 {
        ("<<< THRUSTER BURN", A4)
    } else {
        ("CONJUNCTION CLEARED", A3)
    };
    let blink = if u >= burn_u && u < 0.68 { 0.72 + 0.28 * pulse(tl, 3.0) } else { 1.0 };
    c.text(x, yy + 74.0, 21.0, &pre.f_display, st, 1.2, stc, 0.96 * blink, Align::Left);
    let chip_y = yy + 88.0;
    c.rrect(x, chip_y, right - x, 26.0, 7.0, mulc(accent, 0.10), 0.85);
    c.rrect_stroke(x, chip_y, right - x, 26.0, 7.0, 0.8, accent, 0.35);
    c.text(x + 12.0, chip_y + 17.5, 9.0, &pre.f_mono, "CRASH EXPOSURE 40 EVENTS / 48 S / COLLAPSE TICK 14 / REWIND DELTA 0", 0.4, [0.82, 0.96, 0.88], 0.92, Align::Left);

    c.text(64.0, 900.0, 11.0, &pre.f_mono, "MISS 3 -> 10 / DELTA-V 12 / BURN TICK 13 / COLLISION AVOIDED 1 / ANE < 150 US", 0.6, [0.72, 0.98, 0.78], 0.88, Align::Left);
    c.text(64.0, 926.0, 10.0, &pre.f_mono, "ANE J2 FP16 PLANE / 32 LANES / MAX ABS 1.175E-6 / MAX REL 2.253E-3 / CPU PARITY 1 / HWX EMITTED", 0.45, DIM, 0.95, Align::Left);
}

// ------------------------------------------------------------ scene 4

fn traj_sample(pre: &Pre, tick: f32) -> [[f32; 3]; 3] {
    let tk = tick.max(0.0).min(24.0);
    let i0 = tk.floor() as usize;
    let i1 = (i0 + 1).min(24);
    let f = tk - i0 as f32;
    let a = pre.traj[i0];
    let b = pre.traj[i1];
    let mut out = [[0.0f32; 3]; 3];
    for k in 0..3 {
        for c in 0..3 {
            let v = a[k * 3 + c] + (b[k * 3 + c] - a[k * 3 + c]) * f;
            out[k][c] = v;
        }
    }
    out
}

fn local_proj(p: [f32; 3], lx: f32, ly: f32, ls: f32) -> (f32, f32, f32) {
    let (sa, ca) = 0.62f32.sin_cos();
    let (sb, cb) = 0.40f32.sin_cos();
    let py = p[1] * cb - p[2] * sb;
    let pz = p[1] * sb + p[2] * cb;
    let px = p[0] * ca + pz * sa;
    let pz2 = -p[0] * sa + pz * ca;
    let persp = 3.2 / (3.2 - pz2 * 0.35);
    (lx + px * ls * persp, ly - py * ls * persp, pz2)
}

pub fn draw_scene4(c: &mut Canvas, pre: &Pre, tl: f32) {
    let going_back = tl >= 3.6 && tl < 7.2;
    let recovered = tl >= 7.2;
    let accent = if recovered {
        A3
    } else if going_back {
        A2
    } else {
        A4
    };
    let tick_a = if tl < 3.6 {
        tl / 3.6 * 24.0
    } else if tl < 7.2 {
        24.0 - (tl - 3.6) / 3.6 * 24.0
    } else {
        0.0
    };
    let dir = if going_back { -1.0 } else { 1.0 };
    let tick = tick_a.max(0.0).min(24.0);

    c.panel(PX, PY, PW, PH, accent);
    c.set_clip(PX + 2.0, PY + 2.0, PW - 4.0, PH - 4.0);
    c.glow(PX + 300.0, PY + 400.0, 380.0, [0.10, 0.18, 0.36], 0.16);

    // Earth context on the left.
    let ex = PX + 252.0;
    let ey = PY + 402.0;
    c.draw_earth(ex, ey, 142.0, 0.9 + tl * 0.10, [-0.46, 0.34, 0.82], 0.95, 0.409);
    // Label under Earth.
    c.text(ex, ey + 188.0, 9.5, &pre.f_mono, "EARTH / LEO CONJUNCTION FRAME", 0.5, [0.52, 0.70, 0.84], 0.88, Align::Center);

    // Local 3D conjunction frame driven by the exact integer map trajectory.
    let lx = PX + 748.0;
    let ly = PY + 342.0;
    let ls = 15.0f32;
    for g in -4..=4 {
        let q0 = local_proj([g as f32 * 2.0, -10.0, -8.0], lx, ly, ls);
        let q1 = local_proj([g as f32 * 2.0, -10.0, 8.0], lx, ly, ls);
        c.line(q0.0, q0.1, q1.0, q1.1, [0.22, 0.36, 0.48], 0.24, 0.8);
        let q2 = local_proj([-8.0, -10.0, g as f32 * 2.0], lx, ly, ls);
        let q3 = local_proj([8.0, -10.0, g as f32 * 2.0], lx, ly, ls);
        c.line(q2.0, q2.1, q3.0, q3.1, [0.22, 0.36, 0.48], 0.24, 0.8);
    }
    // Breakup origin marker.
    let origin = local_proj([0.0, 0.0, 0.0], lx, ly, ls);
    let pr = 0.72 + 0.28 * pulse(tl, 0.9);
    let oc = if recovered { A3 } else { accent };
    c.ring(origin.0, origin.1, 22.0 + if recovered { 5.0 * pr } else { 0.0 }, 2.0, oc, 0.70 * pr);
    c.line(origin.0 - 15.0, origin.1, origin.0 + 15.0, origin.1, oc, 0.75, 1.2);
    c.line(origin.0, origin.1 - 15.0, origin.0, origin.1 + 15.0, oc, 0.75, 1.2);
    let olabel = if recovered { "ORIGIN MATCH (7,-5,3)" } else { "BREAKUP ORIGIN (7,-5,3)" };
    c.tag(origin.0 + 30.0, origin.1 - 34.0, 9.5, &pre.f_mono, olabel, oc, 0.92);

    // Full faint path for context.
    let body_cols = [[0.62, 0.94, 1.0], [1.0, 0.58, 0.26], [1.0, 0.36, 0.32]];
    for kind in 0..3 {
        let mut prev = local_proj([pre.traj[0][kind * 3], pre.traj[0][kind * 3 + 1], pre.traj[0][kind * 3 + 2]], lx, ly, ls);
        for i in 1..=24 {
            let p = pre.traj[i];
            let q = local_proj([p[kind * 3], p[kind * 3 + 1], p[kind * 3 + 2]], lx, ly, ls);
            c.line(prev.0, prev.1, q.0, q.1, body_cols[kind], 0.14, 0.9);
            prev = q;
        }
    }
    // Bright trail behind the current tick.
    let trail_span = 12.0f32;
    for kind in 0..3 {
        let base = body_cols[kind];
        let tcol = if going_back { lerp3(base, A2, 0.55) } else { base };
        for b in 1..=14 {
            let frac = b as f32 / 14.0;
            let t0 = tick - dir * (frac - 1.0 / 14.0) * trail_span;
            let t1 = tick - dir * frac * trail_span;
            let s0 = traj_sample(pre, t0);
            let s1 = traj_sample(pre, t1);
            let q0 = local_proj([s0[kind][0], s0[kind][1], s0[kind][2]], lx, ly, ls);
            let q1 = local_proj([s1[kind][0], s1[kind][1], s1[kind][2]], lx, ly, ls);
            let fade = (1.0 - frac).powi(2);
            c.line(q0.0, q0.1, q1.0, q1.1, tcol, 0.65 * fade, 1.6);
        }
        let s = traj_sample(pre, tick);
        let q = local_proj([s[kind][0], s[kind][1], s[kind][2]], lx, ly, ls);
        c.dot(q.0, q.1, if kind == 0 { 4.0 } else { 3.1 }, tcol, if going_back { 0.90 } else { 1.0 });
        if kind == 0 {
            c.brackets(q.0, q.1, 22.0, A1, 0.78, 10.0, 1.5);
        }
        if recovered && kind == 1 {
            c.brackets(origin.0, origin.1, 30.0, A3, 0.80 * pr, 11.0, 1.5);
        }
    }
    let bottom_tag = if tl < 3.6 {
        ("FORWARD TRACE / KESSLER FRAGMENTS SEPARATE", [0.88, 0.92, 0.97])
    } else if going_back {
        ("REVERSE REPLAY / LIFO TRACE TO ORIGIN", [1.0, 0.72, 0.96])
    } else {
        ("DEBRIS BREAKUP ORIGIN (7,-5,3) / EXACT MATCH", [0.72, 0.98, 0.78])
    };
    c.tag(PX + 26.0, PY + PH - 28.0, 10.0, &pre.f_mono, bottom_tag.0, bottom_tag.1, 0.92);
    c.tag(PX + 26.0, PY + 34.0, 10.0, &pre.f_mono, "REVERSE-TIME REWIND / ZERO STORED SNAPSHOTS", [0.95, 0.90, 0.78], 0.90);
    legend(c, pre, PX + PW - 26.0, PY + 34.0, [0.62, 0.94, 1.0], "SATELLITE", 1.0);
    legend(c, pre, PX + PW - 26.0, PY + 54.0, [1.0, 0.58, 0.26], "DEBRIS A / B", 1.0);
    c.reset_clip();
    c.rrect_stroke(PX, PY, PW, PH, 16.0, 1.0, accent, 0.45);

    // Right panel.
    c.panel(RX, PY, RW, PH, accent);
    panel_header(c, pre, RX, PY, RW, "BIT-EXACT REWIND", "ZERO STORED SNAPSHOTS / LIFO REVERSIBLE TICKS", accent);
    let rows = [
        RowSpec { label: "REVCHECK MAX DELTA", value: "0", vcol: [0.92, 0.90, 1.0], vk: 0.95 },
        RowSpec { label: "STORED SNAPSHOTS", value: "0", vcol: [0.92, 0.90, 1.0], vk: 0.95 },
        RowSpec { label: "BREAKUP EPOCH", value: "0", vcol: [0.92, 0.90, 1.0], vk: 0.95 },
        RowSpec { label: "ORIGIN", value: "7 -5 3", vcol: [0.92, 0.90, 1.0], vk: 0.95 },
        RowSpec { label: "GARBAGE BITS", value: "0", vcol: A4, vk: 0.98 },
        RowSpec { label: "LANDAUER", value: "0.000E0 J", vcol: A4, vk: 0.98 },
        RowSpec { label: "STATE RECOVERED", value: "1", vcol: if recovered { A3 } else { [0.48, 0.60, 0.70] }, vk: if recovered { 1.0 } else { 0.7 } },
    ];
    let x = RX + 36.0;
    let right = RX + RW - 36.0;
    for (i, row) in rows.iter().enumerate() {
        receipt_row(c, pre, x, right, PY + 110.0 + i as f32 * 47.0, tl, 0.30 + i as f32 * 0.22, row, accent);
    }
    // Big delta statement.
    let delta_s = "MAX|DELTA| = 0.000000";
    c.text(RX + RW * 0.5, PY + 462.0, 23.0, &pre.f_mono, delta_s, 0.9, [1.0, 0.86, 0.50], 0.97, Align::Center);
    c.add_rect(x, PY + 478.0, right - x, 0.8, accent, 0.22);
    let (st, stc) = if recovered {
        ("STATE RECOVERED", A3)
    } else if going_back {
        ("<<< REWIND", A2)
    } else {
        ("FORWARD >>>", A4)
    };
    c.text(x, PY + 528.0, 23.0, &pre.f_display, st, 1.3, stc, 0.97, Align::Left);
    let tick_i = tick.round() as i32;
    c.text(right, PY + 528.0, 15.0, &pre.f_mono, &format!("TICK {:02} / 24", tick_i), 0.6, [0.74, 0.84, 0.96], 0.92, Align::Right);
    bar(c, x, PY + 548.0, right - x, 10.0, tick / 24.0, stc, None);
    if recovered {
        let a = 0.75 + 0.25 * pulse(tl, 1.6);
        c.text(x, PY + 596.0, 9.5, &pre.f_mono, "ZERO STORED SNAPSHOTS / UNCALL REVERSAL", 0.7, A3, a, Align::Left);
    } else {
        c.text(x, PY + 596.0, 9.5, &pre.f_mono, "REVCHECK MAX DELTA 0 / NO STATE LOSS", 0.7, [0.60, 0.72, 0.86], 0.88, Align::Left);
    }

    c.text(64.0, 900.0, 10.0, &pre.f_mono, "REAL 3D FMM 25K CATALOG / REL RMS 5.0E-5 / 5.5X VS DIRECT / HASH == BRUTE FORCE / MAX DELTA 0", 0.5, [0.90, 0.82, 0.66], 0.88, Align::Left);
    c.text(64.0, 926.0, 10.0, &pre.f_mono, "EXACT 64-BIT J2 GATE PLANE / 3,492,171 GATES / 632,953 WIRES / GARBAGE 0 / LANDAUER 0.0 J / PARITY 288/288", 0.4, DIM, 0.95, Align::Left);
}

// ------------------------------------------------------------ intro / outro

pub fn draw_intro(c: &mut Canvas, pre: &Pre, tl: f32) {
    let p = ease_out_cubic(((tl - 0.15) / 1.0).max(0.0));
    let out = 1.0 - smoothstep(2.35, 2.95, tl);
    // Slow orbit arcs behind the title.
    let cx = 960.0;
    let cy = 540.0;
    let vr = 0.25 + tl * 0.10;
    let vt = 0.50;
    let sc = 470.0;
    let rings = [
        (0.94f32, 0.52f32, 0.10f32, A1, 0.20f32),
        (1.08, 1.02, 1.40, [0.42, 0.62, 1.0], 0.16),
        (0.86, -0.42, 2.30, A2, 0.12),
    ];
    for &(r, inc, raan, col, k) in &rings {
        draw_orbit_ring(c, r, inc, raan, vr, vt, cx, cy, sc, col, k * p, 190, false);
    }
    // A few moving lights along the arcs.
    for i in 0..7 {
        let fi = i as f32;
        let r = [0.94f32, 1.08, 0.86][i % 3];
        let inc = [0.52f32, 1.02, -0.42][i % 3];
        let raan = [0.10f32, 1.40, 2.30][i % 3];
        let ph = fi * 0.83 + tl * (0.35 + 0.07 * i as f32);
        let q = project_view(orbit_pos(r, inc, raan, ph), vr, vt, cx, cy, sc);
        c.dot(q.0, q.1, 2.0, [0.66, 0.92, 1.0], 0.55 * p * out);
    }
    // Title glow and geometry.
    c.glow(cx, cy - 10.0, 520.0, A1, 0.14 * p * out);
    let spacing = 26.0 - 15.0 * p;
    c.text_sh(cx, 548.0, 108.0, &pre.f_display, "ORBIT-REV", spacing, WHITE, p * out, Align::Center);
    // Accent rule grows from the center.
    let lw = 620.0 * ease_out_cubic(((tl - 0.45) / 0.9).max(0.0));
    if lw > 1.0 {
        c.glow(cx, 586.0, lw * 0.35, A1, 0.12 * out);
        c.add_rect(cx - lw * 0.5, 584.5, lw, 1.6, A1, 0.85 * out);
        c.add_rect(cx - lw * 0.5, 584.0, lw, 0.7, lerp3(A1, [1.0, 1.0, 1.0], 0.5), 0.40 * out);
    }
    let a_sub = smoothstep(0.75, 1.45, tl) * out;
    c.text(cx, 636.0, 18.0, &pre.f_medium, "REVERSIBLE 3D ORBITAL MECHANICS + KESSLER DEFENSE", 4.0, [0.80, 0.90, 1.0], 0.92 * a_sub, Align::Center);
    let a_small = smoothstep(1.15, 1.85, tl) * out;
    c.text(cx, 676.0, 11.0, &pre.f_mono, "TIGHTENED KESSLER / RECORDED RADAR + SLR / ANE J2 / EXACT 64-BIT GATE PLANE", 2.0, MUTED, 0.88 * a_small, Align::Center);
    c.text(cx, 424.0, 10.5, &pre.f_mono, "PROOF FILM", 5.0, A1, 0.80 * p * out, Align::Center);
    // Small corner ticks around the title block.
    let bw = 520.0;
    let by0 = 470.0;
    let by1 = 704.0;
    let a_tick = smoothstep(0.4, 1.0, tl) * out;
    for &(bx, by, sx, sy) in &[
        (cx - bw, by0, 1.0f32, 1.0f32),
        (cx + bw, by0, -1.0, 1.0),
        (cx - bw, by1, 1.0, -1.0),
        (cx + bw, by1, -1.0, -1.0),
    ] {
        let xs = if sx > 0.0 { bx } else { bx - 18.0 };
        let ys = if sy > 0.0 { by } else { by - 18.0 };
        c.add_rect(xs, by, 18.0, 1.0, A1, 0.55 * a_tick);
        c.add_rect(bx, ys, 1.0, 18.0, A1, 0.55 * a_tick);
    }
}

pub fn draw_outro(c: &mut Canvas, pre: &Pre, tl: f32) {
    let p = ease_out_cubic((tl / 0.85).max(0.0));
    let cx = 960.0;
    c.glow(cx, 300.0, 460.0, A1, 0.10 * p);
    c.text(cx, 312.0, 42.0, &pre.f_display, "PROVEN ON BARE METAL", 3.0, WHITE, 0.97 * p, Align::Center);
    c.text(cx, 350.0, 11.5, &pre.f_medium, "ORBIT-REV / REVERSIBLE 3D ORBITAL MECHANICS + KESSLER DEFENSE", 2.2, MUTED, 0.90 * smoothstep(0.2, 0.9, tl), Align::Center);
    let cards: [(&str, &str, Col); 6] = [
        ("MAX|DELTA|", "0.000000", A4),
        ("LANDAUER COST", "0.000E0 J", A3),
        ("KESSLER COLLAPSE", "1-3 YEARS", A4),
        ("RECORDED SLR FIT", "179 PTS / 236 SEG", A2),
        ("ANE J2 MAX ABS", "1.175E-6", A3),
        ("EXACT J2 GATE PLANE", "3,492,171 GATES", A1),
    ];
    let cw = 566.0f32;
    let ch = 126.0f32;
    let gx = 28.0f32;
    let gy = 24.0f32;
    let total_w = cw * 2.0 + gx;
    let x0 = (LW - total_w) * 0.5;
    let y0 = 404.0f32;
    for (i, &(label, value, accent)) in cards.iter().enumerate() {
        let col_i = i % 2;
        let row_i = i / 2;
        let rp = ease_out_cubic(((tl - 0.15 - i as f32 * 0.11) / 0.45).max(0.0));
        if rp <= 0.001 {
            continue;
        }
        let slide = (1.0 - rp) * 16.0;
        let x = x0 + col_i as f32 * (cw + gx);
        let y = y0 + row_i as f32 * (ch + gy) + slide;
        c.rrect(x, y, cw, ch, 14.0, [0.016, 0.030, 0.052], 0.78 * rp);
        c.rrect_topglow(x, y, cw, ch, 14.0, accent, 0.14 * rp);
        c.rrect_stroke(x, y, cw, ch, 14.0, 1.0, accent, 0.50 * rp);
        c.add_rect(x + 26.0, y + 26.0, 3.0, 16.0, accent, 0.95 * rp);
        c.text(x + 40.0, y + 39.0, 10.5, &pre.f_mono, label, 1.6, MUTED, 0.92 * rp, Align::Left);
        c.text(x + 28.0, y + 98.0, 34.0, &pre.f_display, value, 1.0, lerp3(accent, WHITE, 0.25), 0.97 * rp, Align::Left);
    }
    let pa = smoothstep(1.1, 1.7, tl);
    if pa > 0.01 {
        c.glow(cx, 878.0, 300.0, A1, 0.10 * pa);
        c.text(cx, 882.0, 14.0, &pre.f_mono, "github.com/savageAZfck/orbit-rev", 1.2, A1, 0.94 * pa, Align::Center);
    }
}

// ------------------------------------------------------------ chrome

pub fn draw_chrome(c: &mut Canvas, pre: &Pre, t: f32, accent: Col) {
    // Top bar.
    c.glow(70.0, 40.0, 12.0, accent, 0.55);
    c.rrect(64.0, 34.0, 10.0, 10.0, 2.5, accent, 0.95);
    c.text(86.0, 47.0, 17.0, &pre.f_display, "ORBIT-REV", 1.6, WHITE, 0.95, Align::Left);
    let xw = 86.0 + pre.f_display.width(17.0, "ORBIT-REV", 1.6) + 18.0;
    c.add_rect(xw, 31.0, 1.0, 18.0, [0.30, 0.42, 0.54], 0.65);
    c.text(xw + 18.0, 46.0, 10.5, &pre.f_medium, "REVERSIBLE 3D ORBITAL MECHANICS / KESSLER DEFENSE", 1.3, MUTED, 0.90, Align::Left);
    let secs = t.max(0.0) as u32;
    let cs = ((t.max(0.0) - secs as f32) * 100.0) as u32;
    let tc = format!("00:{:02}.{:02}", secs, cs.min(99));
    c.text(1856.0, 46.0, 11.0, &pre.f_mono, &tc, 1.0, [0.72, 0.86, 0.96], 0.90, Align::Right);
    let tw = pre.f_mono.width(11.0, &tc, 1.0);
    c.text(1856.0 - tw - 22.0, 46.0, 10.0, &pre.f_mono, "4K / 60 FPS", 1.0, DIM, 0.9, Align::Right);
    c.add_rect(64.0, 66.0, 1792.0, 0.8, [0.24, 0.36, 0.48], 0.55);

    // Bottom chapter timeline.
    let bounds = [(T_S1, T_S2), (T_S2, T_S3), (T_S3, T_S4), (T_S4, T_OUTRO)];
    let labels = [
        "01  KESSLER MODEL",
        "02  BLIND SCREENING",
        "03  AVOIDANCE BURN",
        "04  EXACT REWIND",
    ];
    let seg_w = 436.0f32;
    let gap = 16.0f32;
    let y = 1024.0f32;
    for i in 0..4 {
        let sx = 64.0 + i as f32 * (seg_w + gap);
        let (t0, t1) = bounds[i];
        let active = t >= t0 && t < t1;
        let done = t >= t1;
        let col = if active { accent } else if done { lerp3(accent, MUTED, 0.55) } else { [0.20, 0.30, 0.40] };
        c.rrect(sx, y, seg_w, 3.0, 1.5, col, if active { 0.95 } else { 0.55 });
        if active {
            let f = clamp01((t - t0) / (t1 - t0));
            let w = (seg_w * f).max(3.0);
            c.glow(sx + w, y + 1.5, 14.0, accent, 0.65);
            c.rrect(sx, y, w, 3.0, 1.5, accent, 1.0);
            c.rrect(sx + w - 2.0, y - 4.5, 4.0, 3.0, 1.0, [1.0, 1.0, 1.0], 0.90);
        }
        let lc = if active { accent } else if done { [0.56, 0.68, 0.80] } else { [0.34, 0.44, 0.55] };
        c.text(sx + 1.0, 1052.0, 9.5, &pre.f_medium, labels[i], 1.4, lc, if active { 0.96 } else { 0.85 }, Align::Left);
    }
    let rt = format!("PROOF FILM / 40 SEC");
    c.text(1856.0, 1052.0, 9.0, &pre.f_mono, &rt, 1.2, DIM, 0.85, Align::Right);
}

// ------------------------------------------------------------ frame dispatch

pub fn render_frame(c: &mut Canvas, pre: &Pre, t: f32) {
    let _ = &pre.backdrop;
    draw_stars(c, pre, t);
    if t < T_S1 {
        draw_intro(c, pre, t);
        return;
    }
    if t < T_OUTRO {
        let (scene, tl) = if t < T_S2 {
            (1usize, t - T_S1)
        } else if t < T_S3 {
            (2usize, t - T_S2)
        } else if t < T_S4 {
            (3usize, t - T_S3)
        } else {
            (4usize, t - T_S4)
        };
        let accent = match scene {
            1 => A1,
            2 => A2,
            3 => A3,
            _ => {
                if tl >= 7.2 {
                    A3
                } else if tl >= 3.6 {
                    A2
                } else {
                    A4
                }
            }
        };
        match scene {
            1 => draw_scene1(c, pre, tl),
            2 => draw_scene2(c, pre, tl),
            3 => draw_scene3(c, pre, tl),
            _ => draw_scene4(c, pre, tl),
        }
        draw_chrome(c, pre, t, accent);
    } else {
        draw_outro(c, pre, t - T_OUTRO);
    }
}
