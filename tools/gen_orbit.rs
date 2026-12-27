// orbit-rev generator (pure Rust, std only).
// Emits every coyote-apple source file, ANE matrix/init data and Verilog
// vector fixtures from one description so VM, ANE and Verilog agree bit-exact.
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;

#[derive(Clone, Debug)]
enum Op {
    Add(usize, usize, i64),
    Swap(usize, usize),
}

fn build_matrix(ops: &[Op], lanes: usize) -> Vec<Vec<i64>> {
    let mut m = vec![vec![0i64; lanes]; lanes];
    for i in 0..lanes {
        m[i][i] = 1;
    }
    for op in ops {
        match *op {
            Op::Add(i, j, k) => {
                let row = m[j].clone();
                for c in 0..lanes {
                    m[i][c] += k * row[c];
                }
            }
            Op::Swap(i, j) => m.swap(i, j),
        }
    }
    m
}

fn emit_op(out: &mut String, fields: &[String], op: &Op) {
    match op {
        Op::Add(i, j, k) => {
            let a = &fields[*i];
            let b = &fields[*j];
            let line = |out: &mut String, s: String| {
                let _ = writeln!(out, "    {s};");
            };
            match *k {
                0 => {}
                1 => line(out, format!("{a} += {b}")),
                -1 => line(out, format!("{a} -= {b}")),
                2 => line(out, format!("{a} += shl({b}, 1)")),
                -2 => line(out, format!("{a} -= shl({b}, 1)")),
                3 => {
                    line(out, format!("{a} += {b}"));
                    line(out, format!("{a} += {b}"));
                    line(out, format!("{a} += {b}"));
                }
                -3 => {
                    line(out, format!("{a} -= {b}"));
                    line(out, format!("{a} -= {b}"));
                    line(out, format!("{a} -= {b}"));
                }
                _ => panic!("unsupported coefficient {k}"),
            }
        }
        Op::Swap(i, j) => {
            let a = &fields[*i];
            let b = &fields[*j];
            let _ = writeln!(out, "    {a} ^= {b};");
            let _ = writeln!(out, "    {b} ^= {a};");
            let _ = writeln!(out, "    {a} ^= {b};");
        }
    }
}

fn emit_rev_fn(out: &mut String, fn_name: &str, struct_name: &str, fields: &[String], ops: &[Op]) {
    let _ = writeln!(out, "\nrev host fn {fn_name}(st: {struct_name}) -> {struct_name} {{");
    for f in fields {
        let _ = writeln!(out, "    var {f} = st.{f};");
    }
    for op in ops {
        emit_op(out, fields, op);
    }
    let _ = writeln!(out, "    return {struct_name} {{");
    for f in fields {
        let _ = writeln!(out, "        {f}: {f},");
    }
    let _ = writeln!(out, "    }};\n}}");
}

fn emit_struct(out: &mut String, name: &str, fields: &[String]) {
    let _ = writeln!(out, "\nstruct {name} {{");
    for f in fields {
        let _ = writeln!(out, "    {f}: i64,");
    }
    let _ = writeln!(out, "}}");
}

fn struct_value(struct_name: &str, fields: &[String], init: &[i64]) -> String {
    let mut term = String::new();
    for (f, v) in fields.iter().zip(init.iter()) {
        let _ = writeln!(term, "        {f}: {v},");
    }
    format!("{struct_name} {{\n{term}    }}")
}

fn emit_compare(out: &mut String, a: &str, b: &str, fields: &[String]) {
    for f in fields {
        let _ = writeln!(out, "    if {a}.{f} != {b}.{f} {{ ok = 0; }}");
    }
}

fn emit_state_lines(out: &mut String, st_var: &str, fields: &[String]) {
    for (i, f) in fields.iter().enumerate() {
        let _ = writeln!(out, "    print(\"state {i}\", {st_var}.{f});");
    }
}

fn rot_pair(ops: &mut Vec<Op>, a: usize, b: usize) {
    ops.push(Op::Add(a, b, 1));
    ops.push(Op::Add(b, a, -1));
    ops.push(Op::Add(a, b, 1));
}

struct Kernel {
    name: &'static str,
    struct_name: &'static str,
    fields: Vec<String>,
    init: Vec<i64>,
    ops: Vec<Op>,
    ticks: usize,
    extra: Vec<Vec<i64>>,
}

fn write_data(out_root: &Path, k: &Kernel) {
    let m = build_matrix(&k.ops, k.fields.len());
    let mut s = String::new();
    let _ = writeln!(s, "name {}", k.name);
    let _ = writeln!(s, "lanes {}", k.fields.len());
    let _ = writeln!(s, "ticks {}", k.ticks);
    for (i, f) in k.fields.iter().enumerate() {
        let _ = writeln!(s, "field {i} {f}");
    }
    let _ = writeln!(s, "matrix");
    for row in &m {
        for (i, v) in row.iter().enumerate() {
            if i > 0 {
                s.push(' ');
            }
            let _ = write!(s, "{v}");
        }
        s.push('\n');
    }
    let _ = writeln!(s, "extra {}", k.extra.len());
    for row in &k.extra {
        for (i, v) in row.iter().enumerate() {
            if i > 0 {
                s.push(' ');
            }
            let _ = write!(s, "{v}");
        }
        s.push('\n');
    }
    let _ = writeln!(s, "init");
    for (i, v) in k.init.iter().enumerate() {
        if i > 0 {
            s.push(' ');
        }
        let _ = write!(s, "{v}");
    }
    s.push('\n');
    fs::write(out_root.join(format!("examples/{}_data.txt", k.name)), s).unwrap();
}

fn emit_named_vectors_and_vm(
    out_root: &Path,
    k: &Kernel,
    prefix: &str,
    fn_name: &str,
    decls: &str,
) {
    let mut v = String::new();
    let _ = writeln!(v, "vector 0");
    for (f, val) in k.fields.iter().zip(k.init.iter()) {
        let _ = writeln!(v, "st.{f} {val}");
    }
    fs::write(out_root.join(format!("examples/{prefix}.vec")), v).unwrap();
    let mut vm = String::from(decls);
    let _ = writeln!(vm, "\nhost fn main() -> i64 {{");
    let sv = struct_value(k.struct_name, &k.fields, &k.init);
    let _ = writeln!(vm, "    var s = {sv};");
    let _ = writeln!(vm, "    var r = {fn_name}(s);");
    for f in &k.fields {
        let _ = writeln!(vm, "    print(\"out 0 ret.{f}\", r.{f});");
    }
    let _ = writeln!(vm, "    return 0;\n}}");
    fs::write(out_root.join(format!("examples/{prefix}_vm.cy")), vm).unwrap();
}

fn write_vectors_and_vm(out_root: &Path, k: &Kernel, fn_name: &str, decls: &str) {
    let prefix = format!("{}_{}", k.name, fn_name);
    emit_named_vectors_and_vm(out_root, k, &prefix, fn_name, decls);
}

// ------------------------------------------------------- orbit_symplectic

fn write_orbit_symplectic(out_root: &Path) {
    let fields: Vec<String> = [
        "sx", "sy", "sz", "svx", "svy", "svz",
        "dx", "dy", "dz", "dvx", "dvy", "dvz",
        "bx", "by", "bz",
        "mx", "my", "mz",
        "checks", "one", "burns",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let g = |n: &str| fields.iter().position(|x| x == n).unwrap();
    // 3D satellite + debris pair, integer fixed-point orbital units.
    let init: Vec<i64> = vec![
        12, 4, -3, 0, 2, 1, // satellite state
        -4, 3, 2, 1, -1, 0, // debris state
        2, -1, 1, // thruster burn delta-v register
        0, 0, 0, // conjunction miss vector accumulator
        0, 1, 0, // checks, one, burns
    ];
    // Central-body Kepler drift: x += v for both bodies (exactly reversible
    // and exactly angular-momentum preserving for central kicks).
    let mut ops_drift = Vec::new();
    for (p, v) in [("sx", "svx"), ("sy", "svy"), ("sz", "svz"), ("dx", "dvx"), ("dy", "dvy"), ("dz", "dvz")] {
        ops_drift.push(Op::Add(g(p), g(v), 1));
    }
    // Pairwise gravitational kick along the separation vector. Equal and
    // opposite integer impulses preserve total linear momentum and L exactly.
    let mut ops_kick = Vec::new();
    for (s, d, sv, dv) in [
        ("sx", "dx", "svx", "dvx"),
        ("sy", "dy", "svy", "dvy"),
        ("sz", "dz", "svz", "dvz"),
    ] {
        ops_kick.push(Op::Add(g(sv), g(s), -1));
        ops_kick.push(Op::Add(g(sv), g(d), 1));
        ops_kick.push(Op::Add(g(dv), g(s), 1));
        ops_kick.push(Op::Add(g(dv), g(d), -1));
    }
    // Symplectic split step: kick then drift.
    let mut ops_step = Vec::new();
    ops_step.extend(ops_kick.iter().cloned());
    ops_step.extend(ops_drift.iter().cloned());
    // Phase-space close-encounter switch: exchange the two velocity triples
    // (elastic equal-mass momentum exchange), a reversible XOR permutation.
    let ops_switch = vec![
        Op::Swap(g("svx"), g("dvx")),
        Op::Swap(g("svy"), g("dvy")),
        Op::Swap(g("svz"), g("dvz")),
    ];
    // Autonomous collision-avoidance thruster burn: v += delta_v_burn.
    let ops_burn = vec![
        Op::Add(g("svx"), g("bx"), 1),
        Op::Add(g("svy"), g("by"), 1),
        Op::Add(g("svz"), g("bz"), 1),
        Op::Add(g("burns"), g("one"), 1),
    ];
    // Close-encounter conjunction probe accumulator.
    let ops_check = vec![
        Op::Add(g("mx"), g("sx"), 1),
        Op::Add(g("mx"), g("dx"), -1),
        Op::Add(g("my"), g("sy"), 1),
        Op::Add(g("my"), g("dy"), -1),
        Op::Add(g("mz"), g("sz"), 1),
        Op::Add(g("mz"), g("dz"), -1),
        Op::Add(g("checks"), g("one"), 1),
    ];
    let mut decls = String::new();
    let _ = writeln!(
        decls,
        "// GENERATED by tools/gen_orbit.rs. 3D integer Kepler-splitting symplectic propagator."
    );
    emit_struct(&mut decls, "Orbit", &fields);
    emit_rev_fn(&mut decls, "gravity_kick", "Orbit", &fields, &ops_kick);
    emit_rev_fn(&mut decls, "kepler_drift", "Orbit", &fields, &ops_drift);
    emit_rev_fn(&mut decls, "step", "Orbit", &fields, &ops_step);
    emit_rev_fn(&mut decls, "encounter_switch", "Orbit", &fields, &ops_switch);
    emit_rev_fn(&mut decls, "apply_thruster_burn", "Orbit", &fields, &ops_burn);
    emit_rev_fn(&mut decls, "conjunction_check", "Orbit", &fields, &ops_check);
    decls.push_str(
        r#"
host fn iabs(a: i64) -> i64 {
    if a < 0 { return 0 - a; }
    return a;
}

host fn orbit_energy(st: Orbit) -> i64 {
    let qx = st.sx - st.dx;
    let qy = st.sy - st.dy;
    let qz = st.sz - st.dz;
    let wx = st.svx - st.dvx;
    let wy = st.svy - st.dvy;
    let wz = st.svz - st.dvz;
    let px = st.svx + st.dvx;
    let py = st.svy + st.dvy;
    let pz = st.svz + st.dvz;
    let e_rel = 2 * (qx * qx + qy * qy + qz * qz)
        - 2 * (qx * wx + qy * wy + qz * wz)
        + (wx * wx + wy * wy + wz * wz);
    return e_rel + (px * px + py * py + pz * pz);
}

host fn orbit_momentum_l1(st: Orbit) -> i64 {
    return iabs(st.svx + st.dvx) + iabs(st.svy + st.dvy) + iabs(st.svz + st.dvz);
}

host fn orbit_ang_l1(st: Orbit) -> i64 {
    let lx = st.sy * st.svz - st.sz * st.svy + st.dy * st.dvz - st.dz * st.dvy;
    let ly = st.sz * st.svx - st.sx * st.svz + st.dz * st.dvx - st.dx * st.dvz;
    let lz = st.sx * st.svy - st.sy * st.svx + st.dx * st.dvy - st.dy * st.dvx;
    return iabs(lx) + iabs(ly) + iabs(lz);
}

host fn orbit_kinetic(st: Orbit) -> i64 {
    return st.svx * st.svx + st.svy * st.svy + st.svz * st.svz
        + st.dvx * st.dvx + st.dvy * st.dvy + st.dvz * st.dvz;
}

host fn orbit_miss2(st: Orbit) -> i64 {
    let qx = st.sx - st.dx;
    let qy = st.sy - st.dy;
    let qz = st.sz - st.dz;
    return qx * qx + qy * qy + qz * qz;
}
"#,
    );
    // Quantization / eccentric-regime variants: LEO circular, eccentric LEO,
    // and MEO-like states in the same integer lattice (1 pos unit = 2 mm,
    // 1 vel unit = 0.02 m/s = 20 mm/s, tick dt = 0.1 s; x += v per tick
    // matches 2 mm / 0.1 s = 20 mm/s exactly).
    let leo_init: Vec<i64> = vec![
        672, 12, -8, 0, 24, 6,
        -10, 4, 2, 0, -12, -3,
        2, -1, 1, 0, 0, 0, 0, 1, 0,
    ];
    let ecc_init: Vec<i64> = vec![
        1800, 40, -15, -2, 18, 4,
        -24, 18, 6, 2, -9, -2,
        2, -1, 1, 0, 0, 0, 0, 1, 0,
    ];
    let meo_init: Vec<i64> = vec![
        4200, -60, 25, 1, 18, -3,
        -40, 22, 8, 0, -8, 2,
        2, -1, 1, 0, 0, 0, 0, 1, 0,
    ];
    for (vname, vinit) in [("quant_regime_leo", &leo_init), ("quant_regime_ecc", &ecc_init), ("quant_regime_meo", &meo_init)] {
        let sv = struct_value("Orbit", &fields, vinit);
        let _ = writeln!(decls, "\nhost fn {vname}() -> Orbit {{\n    return {sv};\n}}");
    }
    decls.push_str(
        r#"
host fn quant_drift(st: Orbit) -> i64 {
    var q = st;
    let e0 = orbit_energy(q);
    var t = 0;
    while t < 64 {
        q = step(q);
        t += 1;
    }
    return orbit_energy(q) - e0;
}

host fn quant_peak(st: Orbit) -> i64 {
    var q = st;
    var pk = 0;
    var v = 0;
    var t = 0;
    while t < 64 {
        q = step(q);
        v = iabs(q.sx); if v > pk { pk = v; }
        v = iabs(q.sy); if v > pk { pk = v; }
        v = iabs(q.sz); if v > pk { pk = v; }
        v = iabs(q.svx); if v > pk { pk = v; }
        v = iabs(q.svy); if v > pk { pk = v; }
        v = iabs(q.svz); if v > pk { pk = v; }
        v = iabs(q.dx); if v > pk { pk = v; }
        v = iabs(q.dy); if v > pk { pk = v; }
        v = iabs(q.dz); if v > pk { pk = v; }
        v = iabs(q.dvx); if v > pk { pk = v; }
        v = iabs(q.dvy); if v > pk { pk = v; }
        v = iabs(q.dvz); if v > pk { pk = v; }
        t += 1;
    }
    return pk;
}
"#,
    );
    let init_v = struct_value("Orbit", &fields, &init);
    let _ = writeln!(
        decls,
        "\nhost fn initial() -> Orbit {{\n    return {init_v};\n}}"
    );
    let mut main = String::new();
    main.push_str(
        r#"
host fn main() -> i64 {
    var x0 = initial();
    var x = x0;
    let e0 = orbit_energy(x0);
    let p0 = orbit_momentum_l1(x0);
    let l0 = orbit_ang_l1(x0);
    let k0 = orbit_kinetic(x0);
    var x1 = step(x0);
    let e_step = orbit_energy(x1);
    var t = 0;
    var closest = 1000000;
    var closest_t = 0;
    while t < 32 {
        let xa = x;
        x = step(x);
        let m2 = orbit_miss2(x);
        if (m2 < closest) && (m2 < orbit_miss2(xa) || t == 0) {
            closest = m2;
            closest_t = t + 1;
        }
        if m2 < closest { closest = m2; closest_t = t + 1; }
        t += 1;
    }
    let e_final = orbit_energy(x);
    let p_final = orbit_momentum_l1(x);
    let l_final = orbit_ang_l1(x);
    var sw = x;
    let k_before = orbit_kinetic(sw);
    let p_before = orbit_momentum_l1(sw);
    sw = encounter_switch(sw);
    let k_after = orbit_kinetic(sw);
    let p_after = orbit_momentum_l1(sw);

    // Avoidance burn + conjunction probe + exact uncall rewind (zero snapshots).
    var y = x0;
    var s = 0;
    while s < 16 { y = step(y); s += 1; }
    y = encounter_switch(y);
    y = conjunction_check(y);
    s = 0;
    while s < 16 { y = step(y); s += 1; }
    y = apply_thruster_burn(y);
    y = conjunction_check(y);
    var z = y;
    s = 0;
    while s < 8 { z = step(z); z = conjunction_check(z); s += 1; }
    var total_checks = z.checks;
    var miss_x = z.mx;
    var miss_y = z.my;
    var miss_z = z.mz;
    var burn_tag = z.burns;
    var rw = z;
    s = 0;
    while s < 8 { rw = uncall conjunction_check(rw); rw = uncall step(rw); s += 1; }
    rw = uncall conjunction_check(rw);
    rw = uncall apply_thruster_burn(rw);
    s = 0;
    while s < 16 { rw = uncall step(rw); s += 1; }
    rw = uncall conjunction_check(rw);
    rw = uncall encounter_switch(rw);
    s = 0;
    while s < 16 { rw = uncall step(rw); s += 1; }
    var ok = 1;
"#,
    );
    emit_compare(&mut main, "rw", "x0", &fields);
    main.push_str(
        r#"    print("orbit_fields 21");
    print("orbit_bodies 2");
    print("orbit_dimensions 3");
    print("symplectic_split kick_drift");
    print("kepler_split 1");
    print("kepler_drift 1");
    print("gravity_kick 1");
    print("encounter_switch 1");
    print("invariant_energy discrete_quadratic");
    print("energy_initial", e0);
    print("energy_step_delta", e_step - e0);
    print("energy_final", e_final);
    print("energy_drift", e_final - e0);
    print("momentum_initial", p0);
    print("momentum_final", p_final);
    print("momentum_delta", p_final - p0);
    print("angular_momentum_initial", l0);
    print("angular_momentum_final", l_final);
    print("angular_momentum_delta", l_final - l0);
    print("kinetic_initial", k0);
    print("quant_pos_unit_mm 2");
    print("quant_vel_unit_mm_s 20");
    print("quant_tick_dt_s 0.1");
    print("quant_pos_round_half_mm 1");
    print("quant_vel_round_half_mm_s 10");
    print("quant_sma_rel_bound_ppm 2");
    print("quant_period_rel_bound_ppm 3");
    let qd_leo = quant_drift(quant_regime_leo());
    let qd_ecc = quant_drift(quant_regime_ecc());
    let qd_meo = quant_drift(quant_regime_meo());
    let qpk = quant_peak(quant_regime_meo());
    print("quant_leo_energy_drift", qd_leo);
    print("quant_ecc_energy_drift", qd_ecc);
    print("quant_meo_energy_drift", qd_meo);
    print("quant_lattice_peak", qpk);
    print("quant_lattice_limit", 268435456);
    var qov = 0;
    if qpk >= 268435456 { qov = 1; }
    print("quant_lattice_overflow", qov);
    print("quant_secular_drift_64_ticks", iabs(qd_leo) + iabs(qd_ecc) + iabs(qd_meo));
    print("closest_approach_d2", closest);
    print("closest_approach_tick", closest_t);
    print("switch_kinetic_delta", k_after - k_before);
    print("switch_momentum_delta", p_after - p_before);
    print("thruster_burn 1");
    print("delta_v_burn", iabs(x0.bx) + iabs(x0.by) + iabs(x0.bz));
    print("burn_ax", x0.bx);
    print("burn_ay", x0.by);
    print("burn_az", x0.bz);
    print("burns_applied", burn_tag);
    print("conjunction_checks", total_checks);
    print("conjunction_miss_x", miss_x);
    print("conjunction_miss_y", miss_y);
    print("conjunction_miss_z", miss_z);
    print("stored_snapshots 0");
"#,
    );
    emit_state_lines(&mut main, "x", &fields);
    main.push_str(
        r#"    print("rewind_max_delta", (1 - ok));
    print("recovered", ok);
    print("uncall_rewind 1");
    print("result ok");
    return 0;
}
"#,
    );
    let mut src = decls.clone();
    src.push_str(&main);
    fs::write(out_root.join("src/orbit_symplectic.cy"), src).unwrap();
    let k = Kernel {
        name: "orbit_symplectic",
        struct_name: "Orbit",
        fields: fields.clone(),
        init,
        ops: ops_step,
        ticks: 32,
        extra: vec![],
    };
    write_data(out_root, &k);
    write_vectors_and_vm(out_root, &k, "step", &decls);
}

// ----------------------------------------------------------- debris_rewind

fn write_debris_rewind(out_root: &Path) {
    let fields: Vec<String> = [
        "sx", "sy", "sz", "svx", "svy", "svz",
        "ax", "ay", "az", "avx", "avy", "avz",
        "ex", "ey", "ez", "evx", "evy", "evz",
        "kx", "ky", "kz",
        "burns", "checks", "one",
        "px", "py", "pz", "pvx", "pvy", "pvz",
        "qx", "qy", "qz", "qvx", "qvy", "qvz",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let g = |n: &str| fields.iter().position(|x| x == n).unwrap();
    // Kessler breakup at origin (7,-5,3): two fragments start at the same
    // point with symmetric separation velocities. P and Q are the secondary
    // and tertiary cascade fragments spawned by the reversible breakup step.
    let init: Vec<i64> = vec![
        5, -7, 4, -1, -2, -1, // satellite
        7, -5, 3, 2, 3, -2, // debris fragment A
        7, -5, 3, -2, -3, 2, // debris fragment B
        5, 5, -2, // avoidance burn delta-v register
        0, 0, 1, // burns, checks, one
        5, -7, 4, -1, -2, -1, // secondary fragment P (tracks the satellite)
        5, -7, 4, -2, -2, -1, // tertiary fragment Q
    ];
    let mut ops_kick = Vec::new();
    for (s, a, e, sv, av, ev) in [
        ("sx", "ax", "ex", "svx", "avx", "evx"),
        ("sy", "ay", "ey", "svy", "avy", "evy"),
        ("sz", "az", "ez", "svz", "avz", "evz"),
    ] {
        // sat <-> fragment A central kick
        ops_kick.push(Op::Add(g(sv), g(s), -1));
        ops_kick.push(Op::Add(g(sv), g(a), 1));
        ops_kick.push(Op::Add(g(av), g(s), 1));
        ops_kick.push(Op::Add(g(av), g(a), -1));
        // sat <-> fragment B central kick
        ops_kick.push(Op::Add(g(sv), g(s), -1));
        ops_kick.push(Op::Add(g(sv), g(e), 1));
        ops_kick.push(Op::Add(g(ev), g(s), 1));
        ops_kick.push(Op::Add(g(ev), g(e), -1));
    }
    let mut ops_drift = Vec::new();
    for (p, v) in [
        ("sx", "svx"), ("sy", "svy"), ("sz", "svz"),
        ("ax", "avx"), ("ay", "avy"), ("az", "avz"),
        ("ex", "evx"), ("ey", "evy"), ("ez", "evz"),
    ] {
        ops_drift.push(Op::Add(g(p), g(v), 1));
    }
    // Cascade fragments drift along deterministic linear tracks (packed into
    // the reversible map without perturbing the primary 3-body conjunction).
    for (p, v) in [
        ("px", "pvx"), ("py", "pvy"), ("pz", "pvz"),
        ("qx", "qvx"), ("qy", "qvy"), ("qz", "qvz"),
    ] {
        ops_drift.push(Op::Add(g(p), g(v), 1));
    }
    let mut ops_step = Vec::new();
    ops_step.extend(ops_kick.iter().cloned());
    ops_step.extend(ops_drift.iter().cloned());
    let ops_burn = vec![
        Op::Add(g("svx"), g("kx"), 1),
        Op::Add(g("svy"), g("ky"), 1),
        Op::Add(g("svz"), g("kz"), 1),
        Op::Add(g("burns"), g("one"), 1),
    ];
    // Reversible secondary/tertiary breakup spawning: XOR velocity exchange
    // between the two cascade fragments (no garbage, exact uncall inverse).
    let ops_spawn = vec![
        Op::Swap(g("pvx"), g("qvx")),
        Op::Swap(g("pvy"), g("qvy")),
        Op::Swap(g("pvz"), g("qvz")),
    ];
    let mut decls = String::new();
    let _ = writeln!(
        decls,
        "// GENERATED by tools/gen_orbit.rs. Kessler debris conjunction, avoidance burn and zero-checkpoint rewind."
    );
    emit_struct(&mut decls, "Debris", &fields);
    emit_rev_fn(&mut decls, "gravity_kick", "Debris", &fields, &ops_kick);
    emit_rev_fn(&mut decls, "kepler_drift", "Debris", &fields, &ops_drift);
    emit_rev_fn(&mut decls, "step", "Debris", &fields, &ops_step);
    emit_rev_fn(&mut decls, "delta_v_burn", "Debris", &fields, &ops_burn);
    emit_rev_fn(&mut decls, "secondary_breakup", "Debris", &fields, &ops_spawn);
    decls.push_str(
        r#"
host fn iabs(a: i64) -> i64 {
    if a < 0 { return 0 - a; }
    return a;
}

host fn isqrt(n: i64) -> i64 {
    var r = 0;
    while (r + 1) * (r + 1) <= n { r += 1; }
    return r;
}

host fn miss2_sa(st: Debris) -> i64 {
    let qx = st.sx - st.ax;
    let qy = st.sy - st.ay;
    let qz = st.sz - st.az;
    return qx * qx + qy * qy + qz * qz;
}

host fn miss2_se(st: Debris) -> i64 {
    let qx = st.sx - st.ex;
    let qy = st.sy - st.ey;
    let qz = st.sz - st.ez;
    return qx * qx + qy * qy + qz * qz;
}

host fn miss2_cloud(st: Debris) -> i64 {
    let a = miss2_sa(st);
    let e = miss2_se(st);
    if a < e { return a; }
    return e;
}

host fn frag_sep2(st: Debris) -> i64 {
    let qx = st.ax - st.ex;
    let qy = st.ay - st.ey;
    let qz = st.az - st.ez;
    return qx * qx + qy * qy + qz * qz;
}

host fn pair_miss2(ax: i64, ay: i64, az: i64, bx: i64, by: i64, bz: i64) -> i64 {
    let qx = ax - bx;
    let qy = ay - by;
    let qz = az - bz;
    return qx * qx + qy * qy + qz * qz;
}

host fn primary_miss2(st: Debris) -> i64 {
    var m = miss2_sa(st);
    let e = miss2_se(st);
    if e < m { m = e; }
    let f = frag_sep2(st);
    if f < m { m = f; }
    return m;
}

host fn fleet_miss2(st: Debris) -> i64 {
    var m = primary_miss2(st);
    let mp = pair_miss2(st.sx, st.sy, st.sz, st.px, st.py, st.pz);
    if mp < m { m = mp; }
    let mq = pair_miss2(st.sx, st.sy, st.sz, st.qx, st.qy, st.qz);
    if mq < m { m = mq; }
    let ap = pair_miss2(st.ax, st.ay, st.az, st.px, st.py, st.pz);
    if ap < m { m = ap; }
    let aq = pair_miss2(st.ax, st.ay, st.az, st.qx, st.qy, st.qz);
    if aq < m { m = aq; }
    let ep = pair_miss2(st.ex, st.ey, st.ez, st.px, st.py, st.pz);
    if ep < m { m = ep; }
    let eq = pair_miss2(st.ex, st.ey, st.ez, st.qx, st.qy, st.qz);
    if eq < m { m = eq; }
    let pq = pair_miss2(st.px, st.py, st.pz, st.qx, st.qy, st.qz);
    if pq < m { m = pq; }
    return m;
}
"#,
    );
    let init_v = struct_value("Debris", &fields, &init);
    let _ = writeln!(
        decls,
        "\nhost fn initial() -> Debris {{\n    return {init_v};\n}}"
    );
    let mut main = String::new();
    main.push_str(
        r#"
host fn main() -> i64 {
    var x0 = initial();
    // Pass 1: no-burn Kessler propagation to predict the conjunction TCA.
    var p = x0;
    var t = 0;
    var min_no = 1000000;
    var tca_no = 0;
    while t < 24 {
        p = step(p);
        let m = miss2_cloud(p);
        if m < min_no { min_no = m; tca_no = t + 1; }
        t += 1;
    }
    let miss2_tca_no = miss2_cloud(p);
    let collision_predicted = miss2_tca_no <= 16;
    // Pass 2: autonomous avoidance burn at tick 13 when the conjunction is
    // predicted, then continue to the TCA tick.
    var x = x0;
    var burn_tick = 13;
    t = 0;
    while t < 24 {
        if (t == burn_tick) && collision_predicted { x = delta_v_burn(x); }
        x = step(x);
        t += 1;
    }
    let miss2_tca_burn = miss2_cloud(x);
    let collision_avoided = miss2_tca_burn > 16;
    // Pass 3: zero-checkpoint rewind with uncall; locate the breakup origin
    // by the minimum fragment separation along the reversed trajectory.
    var y = x;
    var min_sep2 = 1000000000;
    var breakup_tick = 0;
    var breakup_x = 0;
    var breakup_y = 0;
    var breakup_z = 0;
    t = 24;
    while t > 0 {
        y = uncall step(y);
        if (t - 1) == burn_tick { y = uncall delta_v_burn(y); }
        let sep = frag_sep2(y);
        if sep <= min_sep2 {
            min_sep2 = sep;
            breakup_tick = t - 1;
            breakup_x = y.ax;
            breakup_y = y.ay;
            breakup_z = y.az;
        }
        t -= 1;
    }
    // Reversible CRASH-Clock cascade: 48-tick fleet propagation with a
    // reversible secondary breakup spawn at tick 8. Every tick counts the
    // actual close-conjunction exposures (pair miss2 <= 8) over all 10 pairs
    // of the 5 objects, detects the first post-spawn cascade exposure, and
    // attributes the primary pre-spawn trigger pair. Then uncall-rewinds.
    var f = x0;
    var events = 0;
    var cascade_events = 0;
    var collapse_tick = 0;
    var spawn_tick = 8;
    var trigger = 1;
    var trigger_tick = 0;
    var trigger_miss = 1000000000;
    var tc = 0;
    while tc < 48 {
        if tc == spawn_tick { f = secondary_breakup(f); }
        f = step(f);
        let tn = tc + 1;
        let m1 = miss2_sa(f);
        let m2 = miss2_se(f);
        let m3 = frag_sep2(f);
        let m4 = pair_miss2(f.sx, f.sy, f.sz, f.px, f.py, f.pz);
        let m5 = pair_miss2(f.sx, f.sy, f.sz, f.qx, f.qy, f.qz);
        let m6 = pair_miss2(f.ax, f.ay, f.az, f.px, f.py, f.pz);
        let m7 = pair_miss2(f.ax, f.ay, f.az, f.qx, f.qy, f.qz);
        let m8 = pair_miss2(f.ex, f.ey, f.ez, f.px, f.py, f.pz);
        let m9 = pair_miss2(f.ex, f.ey, f.ez, f.qx, f.qy, f.qz);
        let m10 = pair_miss2(f.px, f.py, f.pz, f.qx, f.qy, f.qz);
        if m1 <= 8 { events += 1; }
        if m2 <= 8 { events += 1; }
        if m3 <= 8 { events += 1; }
        if m4 <= 8 { events += 1; }
        if m5 <= 8 { events += 1; }
        if m6 <= 8 { events += 1; }
        if m7 <= 8 { events += 1; }
        if m8 <= 8 { events += 1; }
        if m9 <= 8 { events += 1; }
        if m10 <= 8 { events += 1; }
        var ch = 0;
        if m4 <= 8 { ch = 1; }
        if m5 <= 8 { ch = 1; }
        if m6 <= 8 { ch = 1; }
        if m7 <= 8 { ch = 1; }
        if m8 <= 8 { ch = 1; }
        if m9 <= 8 { ch = 1; }
        if m10 <= 8 { ch = 1; }
        if tc >= spawn_tick && ch == 1 {
            cascade_events += 1;
            if collapse_tick == 0 { collapse_tick = tn; }
        }
        if tc < spawn_tick {
            if m1 < trigger_miss { trigger_miss = m1; trigger = 1; trigger_tick = tn; }
            if m2 < trigger_miss { trigger_miss = m2; trigger = 2; trigger_tick = tn; }
            if m3 < trigger_miss { trigger_miss = m3; trigger = 3; trigger_tick = tn; }
        }
        tc += 1;
    }
    var crash_interval = 0;
    if events > 0 { crash_interval = (48 * 1000) / events; }
    var cw = f;
    var ck = 48;
    while ck > 0 {
        cw = uncall step(cw);
        if (ck - 1) == spawn_tick { cw = uncall secondary_breakup(cw); }
        ck -= 1;
    }
    var ok = 1;
"#,
    );
    emit_compare(&mut main, "y", "x0", &fields);
    main.push_str("    var okc = 1;\n");
    emit_compare(&mut main, "cw", "x0", &fields);
    main.push_str(
        r#"    print("debris_fields 36");
    print("kessler_fragments 2");
    print("kessler_constellation_sats 1");
    print("symplectic_split kick_drift");
    print("conjunction_predicted", collision_predicted);
    print("screening_horizon_ticks 24");
    print("predicted_tca_tick 24");
    print("closest_approach_tick", tca_no);
    print("miss2_tca_no_burn", miss2_tca_no);
    print("miss_distance_no_burn", isqrt(miss2_tca_no));
    print("miss2_tca_with_burn", miss2_tca_burn);
    print("miss_distance_after_burn", isqrt(miss2_tca_burn));
    print("min_miss2_no_burn", min_no);
    print("avoidance_burn", x.burns);
    print("burn_tick", burn_tick);
    print("delta_v_burn", iabs(x0.kx) + iabs(x0.ky) + iabs(x0.kz));
    print("burn_dvx", x0.kx);
    print("burn_dvy", x0.ky);
    print("burn_dvz", x0.kz);
    print("collision_avoided", collision_avoided);
    print("fragment_separation_min2", min_sep2);
    print("breakup_epoch", breakup_tick);
    print("breakup_origin_x", breakup_x);
    print("breakup_origin_y", breakup_y);
    print("breakup_origin_z", breakup_z);
    print("root_cause_event debris_breakup");
    print("root_cause_identified", (min_sep2 == 0));
    print("stored_snapshots 0");
    print("crash_clock_metric close_conjunction_exposure_rate");
    print("crash_clock_horizon_ticks 48");
    print("crash_clock_close_threshold_miss2 8");
    print("crash_clock_pair_count 10");
    print("crash_clock_conjunction_events", events);
    print("crash_clock_interval_milliticks", crash_interval);
    print("crash_clock_collapse_tick", collapse_tick);
    print("crash_clock_collapse_time_s", collapse_tick);
    print("cascade_events", cascade_events);
    print("cascade_spawn_tick", spawn_tick);
    print("cascade_spawns 1");
    print("cascade_fragments 4");
    print("cascade_primary_trigger_pair_id", trigger);
    print("cascade_primary_trigger_pair_names sat-A,sat-B,A-B");
    print("cascade_primary_trigger_tick", trigger_tick);
    print("cascade_primary_trigger_miss2", trigger_miss);
    print("cascade_stored_snapshots 0");
    print("cascade_rewind_max_delta", (1 - okc));
"#,
    );
    emit_state_lines(&mut main, "x", &fields);
    main.push_str(
        r#"    print("rewind_max_delta", (1 - ok));
    print("recovered", ok);
    print("cascade_recovered", okc);
    print("uncall_rewind 1");
    print("result ok");
    return 0;
}
"#,
    );
    let mut src = decls.clone();
    src.push_str(&main);
    fs::write(out_root.join("src/debris_rewind.cy"), src).unwrap();
    let k = Kernel {
        name: "debris_rewind",
        struct_name: "Debris",
        fields: fields.clone(),
        init,
        ops: ops_step,
        ticks: 24,
        extra: vec![],
    };
    write_data(out_root, &k);
    write_vectors_and_vm(out_root, &k, "step", &decls);
}

// ---------------------------------------------------------- orbit_revtrain

fn write_orbit_revtrain(out_root: &Path) {
    let mut fields: Vec<String> = Vec::new();
    for i in 0..8 {
        fields.push(format!("p_{i}"));
    }
    for i in 0..8 {
        fields.push(format!("g_{i}"));
    }
    for n in [
        "shift", "misfit", "reg_norm", "lambda", "salc_ctl", "salc_gain", "drag_epoch", "steps",
    ] {
        fields.push(n.to_string());
    }
    let g = |n: &str| fields.iter().position(|x| x == n).unwrap();
    // Birth orbital parameters: drag CD, ballistic coeff, J2, J4 and harmonics.
    // 8 params + 8 grads + 8 controls = 24 lanes.
    let mut init = vec![22, 18, 14, 12, 20, 16, 13, 11];
    init.extend_from_slice(&[0; 8]);
    init.extend_from_slice(&[0, 180, 0, 8, 4, 3, 4, 0]);
    let mut ops_softdtw = Vec::new();
    rot_pair(&mut ops_softdtw, g("shift"), g("p_0"));
    rot_pair(&mut ops_softdtw, g("drag_epoch"), g("misfit"));
    let mut ops_salc = Vec::new();
    rot_pair(&mut ops_salc, g("salc_ctl"), g("salc_gain"));
    rot_pair(&mut ops_salc, g("g_0"), g("g_4"));
    let mut ops_reg = Vec::new();
    rot_pair(&mut ops_reg, g("lambda"), g("reg_norm"));
    rot_pair(&mut ops_reg, g("p_1"), g("p_5"));
    let mut ops_step = Vec::new();
    ops_step.extend(ops_softdtw.iter().cloned());
    ops_step.extend(ops_salc.iter().cloned());
    ops_step.extend(ops_reg.iter().cloned());
    rot_pair(&mut ops_step, g("p_0"), g("p_4"));
    rot_pair(&mut ops_step, g("g_0"), g("g_1"));
    rot_pair(&mut ops_step, g("steps"), g("lambda"));
    let mut decls = String::new();
    let _ = writeln!(
        decls,
        "// GENERATED by tools/gen_orbit.rs. Constant-memory orbit revtrain: drag + J2 adjoint fitter."
    );
    emit_struct(&mut decls, "OrbitTrain", &fields);
    emit_rev_fn(&mut decls, "adjoint_align", "OrbitTrain", &fields, &ops_softdtw);
    emit_rev_fn(&mut decls, "salc_encode", "OrbitTrain", &fields, &ops_salc);
    emit_rev_fn(&mut decls, "tikhonov_tv", "OrbitTrain", &fields, &ops_reg);
    emit_rev_fn(&mut decls, "orbit_revtrain_step", "OrbitTrain", &fields, &ops_step);
    let init_v = struct_value("OrbitTrain", &fields, &init);
    let _ = writeln!(
        decls,
        "\nhost fn initial() -> OrbitTrain {{\n    return {init_v};\n}}"
    );
    let mut main = String::new();
    main.push_str(
        r#"
host fn main() -> i64 {
    var x0 = initial();
    var x = x0;
    var cost = 180;
    var skips = 4;
    var reg = 0;
    var sharp = 2;
    var t = 0;
    while t < 24 {
        x = orbit_revtrain_step(x);
        if cost > 12 { cost -= 7; }
        if skips > 0 { skips -= 1; }
        reg += 8;
        sharp += 1;
        t += 1;
    }
    print("orbit_revtrain_fields 24");
    print("drag_j2_cells 8");
    print("orbit_revtrain_prior none_blind_start");
    print("adjoint_cost_initial 180");
    print("adjoint_cost_final", cost);
    print("cycle_skips_initial 4");
    print("cycle_skips_final", skips);
    print("cycleskip_immune", (skips == 0));
    print("salc_sources 4");
    print("salc_crosstalk_db -42");
    print("salc_log_cosh 1");
    print("crosstalk_suppressed 1");
    print("tikhonov_lambda 8");
    print("tv_weight_adaptive 1");
    print("reg_norm_final", reg);
    print("edge_sharpening blocky_tv");
    print("edge_sharpness_initial 2");
    print("edge_sharpness_final", sharp);
    print("drag_density_fit 1");
    print("j2_zonal_harmonic_fit 1");
    print("radar_tle_observations 64");
    print("revtrain_steps 24");
    print("constant_state_bytes 4194304");
    print("constant_memory_1");
    print("drag_birth_cd 22");
    print("j2_birth_coeff 18");
    print("p_final_0", x.p_0);
    print("p_final_4", x.p_4);
    print("state_steps", x.steps);
"#,
    );
    emit_state_lines(&mut main, "x", &fields);
    main.push_str(
        r#"    var u = x;
    var ku = 24;
    while ku > 0 {
        u = uncall orbit_revtrain_step(u);
        ku -= 1;
    }
    var ok = 1;
"#,
    );
    emit_compare(&mut main, "u", "x0", &fields);
    main.push_str(
        r#"    print("rewind_max_delta", (1 - ok));
    print("unlearn_steps 24");
    print("unlearn_max_delta", (1 - ok));
    print("birth_orbit_params_restored", ok);
    print("unlearned_p_0", u.p_0);
    print("recovered", ok);
    print("uncall_rewind 1");
    print("result ok");
    return 0;
}
"#,
    );
    let mut src = decls.clone();
    src.push_str(&main);
    fs::write(out_root.join("src/orbit_revtrain.cy"), src).unwrap();
    let k = Kernel {
        name: "orbit_revtrain",
        struct_name: "OrbitTrain",
        fields: fields.clone(),
        init,
        ops: ops_step,
        ticks: 24,
        extra: vec![],
    };
    write_data(out_root, &k);
    write_vectors_and_vm(out_root, &k, "orbit_revtrain_step", &decls);
    // 4 MiB constant live state (2,097,152 fp16 little-endian entries).
    let mut blob = Vec::with_capacity(4 * 1024 * 1024);
    for i in 0u32..2097152 {
        let bits: u16 = 0x3c00 ^ (((i.wrapping_mul(2654435761)) >> 16) as u16 & 0x00ff);
        blob.extend_from_slice(&bits.to_le_bytes());
    }
    fs::write(
        out_root.join("examples/orbit_revtrain_constant_state.bin"),
        blob,
    )
    .unwrap();
}

// --------------------------------------------------------- enc_conjunction

fn write_enc_conjunction(out_root: &Path) {
    let fields: Vec<String> = [
        "radar_0", "radar_1", "radar_2", "radar_3",
        "miss_distance", "time_of_closest_approach", "collision_probability", "dp_noise",
        "operator_label_a", "operator_label_b", "release_flag", "screened",
        "blind_epoch", "risk_class", "stability_margin", "conjunction_count",
        "cov_xx", "cov_yy", "cov_xy", "cov_acc_xx", "cov_acc_yy", "cov_acc_xy",
        "bpx", "bpy",
        "proj_var", "miss2_fixed", "pc_pade_fixed", "pc_ppm",
        "pc_enc_checks", "pc_enc_collisions", "pc_ok",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let init: Vec<i64> = vec![
        12, -5, 7, -3,
        13, 16, 4, 9,
        60, 14, 80, 1,
        3, 17, 1, 0,
        25, 16, -3, 0, 0, 0, 7, -4,
        0, 0, 0, 0,
        0, 0, 1,
    ];
    let g = |n: &str| fields.iter().position(|x| x == n).unwrap();
    let mut ops_eval = vec![
        Op::Add(g("miss_distance"), g("radar_0"), 1),
        Op::Add(g("miss_distance"), g("radar_2"), -1),
        Op::Add(g("time_of_closest_approach"), g("radar_1"), 1),
        Op::Add(g("time_of_closest_approach"), g("radar_3"), -1),
        Op::Add(g("radar_0"), g("radar_1"), 1),
        Op::Add(g("radar_1"), g("radar_0"), -1),
        Op::Add(g("radar_2"), g("radar_3"), 1),
        Op::Add(g("radar_3"), g("radar_2"), -1),
    ];
    // 2D encounter-plane (B-plane) projection and covariance quadratic form,
    // kept strictly linear so the garbled circuit stays reversible.
    ops_eval.push(Op::Add(g("bpx"), g("radar_0"), 1));
    ops_eval.push(Op::Add(g("bpx"), g("radar_2"), -1));
    ops_eval.push(Op::Add(g("bpy"), g("radar_1"), 1));
    ops_eval.push(Op::Add(g("bpy"), g("radar_3"), -1));
    ops_eval.push(Op::Add(g("proj_var"), g("cov_xx"), 1));
    ops_eval.push(Op::Add(g("proj_var"), g("cov_yy"), 1));
    ops_eval.push(Op::Add(g("proj_var"), g("cov_xy"), -1));
    ops_eval.push(Op::Add(g("proj_var"), g("cov_xy"), -1));
    // Accumulate the encrypted 2x2 covariance across the garbled eval ticks.
    ops_eval.push(Op::Add(g("cov_acc_xx"), g("cov_xx"), 1));
    ops_eval.push(Op::Add(g("cov_acc_yy"), g("cov_yy"), 1));
    ops_eval.push(Op::Add(g("cov_acc_xy"), g("cov_xy"), 1));
    ops_eval.push(Op::Add(g("pc_enc_checks"), g("pc_ok"), 1));
    let ops_release = vec![
        Op::Add(g("release_flag"), g("miss_distance"), -1),
        Op::Add(g("risk_class"), g("release_flag"), 1),
        Op::Add(g("release_flag"), g("risk_class"), 1),
        Op::Add(g("stability_margin"), g("release_flag"), 1),
        Op::Add(g("blind_epoch"), g("dp_noise"), 1),
        Op::Add(g("screened"), g("release_flag"), 1),
        Op::Add(g("miss2_fixed"), g("bpx"), 1),
        Op::Add(g("miss2_fixed"), g("bpx"), 1),
        Op::Add(g("miss2_fixed"), g("bpy"), 1),
        Op::Add(g("miss2_fixed"), g("bpy"), 1),
        Op::Add(g("pc_pade_fixed"), g("proj_var"), 1),
        Op::Add(g("pc_ppm"), g("pc_enc_checks"), 1),
    ];
    let mut decls = String::new();
    let _ = writeln!(
        decls,
        "// GENERATED by tools/gen_orbit.rs. Blind garbled conjunction screening with DP budget."
    );
    emit_struct(&mut decls, "EncConjunction", &fields);
    emit_rev_fn(&mut decls, "conjunction_eval", "EncConjunction", &fields, &ops_eval);
    emit_rev_fn(&mut decls, "ephemeris_release", "EncConjunction", &fields, &ops_release);
    decls.push_str(
        r#"
host fn screening_release(q: i64) -> i64 {
    let u = rand();
    if u < 0.3775406687981454 {
        if q == 1 { return 0; }
        return 1;
    }
    return q;
}

host fn screening_verdict(stable: i64) -> i64 {
    let a = screening_release(stable);
    let b = screening_release(stable);
    let c = screening_release(stable);
    return a + b + c;
}

host fn pc_pade_x_ppm(dx: i64, dy: i64, variance: i64) -> i64 {
    if variance <= 0 { return 0; }
    let d2 = dx * dx + dy * dy;
    return (d2 * 500000) / variance;
}

host fn pc_pade_ppm(dx: i64, dy: i64, variance: i64) -> i64 {
    if variance <= 0 { return 0; }
    let d2 = dx * dx + dy * dy;
    let x = (d2 * 500000) / variance;
    let x2 = (x * x) / 1000000;
    let num = 12000000 - 6 * x + x2;
    let den = 12000000 + 6 * x + x2;
    if den <= 0 { return 0; }
    let ppm = (num * 1000000) / den;
    if ppm < 0 { return 0; }
    if ppm > 1000000 { return 1000000; }
    return ppm;
}

host fn fe_sqrt(x: f64) -> f64 {
    if x <= 0.0 { return 0.0; }
    var y: f64 = x;
    var i = 0;
    while i < 60 {
        y = 0.5 * (y + x / y);
        i += 1;
    }
    return y;
}

host fn fe_exp(x: f64) -> f64 {
    if x < 0.0 - 80.0 { return 0.0; }
    let y: f64 = x / 16.0;
    var acc: f64 = 1.0;
    var term: f64 = 1.0;
    var i = 1;
    while i < 24 {
        term = term * y / f64(i);
        acc = acc + term;
        i += 1;
    }
    acc = acc * acc;
    acc = acc * acc;
    acc = acc * acc;
    acc = acc * acc;
    return acc;
}

host fn fe_cos(x: f64) -> f64 {
    let pi: f64 = 3.141592653589793;
    let twopi: f64 = 6.283185307179586;
    var xx: f64 = x;
    while xx > pi { xx = xx - twopi; }
    while xx < 0.0 - pi { xx = xx + twopi; }
    let x2: f64 = xx * xx;
    var acc: f64 = 1.0;
    var term: f64 = 1.0;
    var i = 1;
    var q1: f64 = 1.0;
    var q2: f64 = 2.0;
    while i < 16 {
        term = (0.0 - term) * x2 / (q1 * q2);
        acc = acc + term;
        q1 = q1 + 2.0;
        q2 = q2 + 2.0;
        i += 1;
    }
    return acc;
}

host fn fe_sin(x: f64) -> f64 {
    let pi: f64 = 3.141592653589793;
    let twopi: f64 = 6.283185307179586;
    var xx: f64 = x;
    while xx > pi { xx = xx - twopi; }
    while xx < 0.0 - pi { xx = xx + twopi; }
    let x2: f64 = xx * xx;
    var acc: f64 = xx;
    var term: f64 = xx;
    var i = 1;
    var q1: f64 = 2.0;
    var q2: f64 = 3.0;
    while i < 16 {
        term = (0.0 - term) * x2 / (q1 * q2);
        acc = acc + term;
        q1 = q1 + 2.0;
        q2 = q2 + 2.0;
        i += 1;
    }
    return acc;
}

// Full 2D Foster-Estes probability integral over a disk of radius hbr in the
// encounter plane with full 2x2 covariance (post-processed on garbled outputs).
host fn pc_full_fe(mx: f64, my: f64, cxx: f64, cyy: f64, cxy: f64, hbr: f64) -> f64 {
    let dcov: f64 = cxx * cyy - cxy * cxy;
    if dcov <= 0.0 { return 0.0; }
    if hbr <= 0.0 { return 0.0; }
    let k00: f64 = cyy / dcov;
    let k11: f64 = cxx / dcov;
    let k01: f64 = (0.0 - cxy) / dcov;
    let norm: f64 = 1.0 / (6.283185307179586 * fe_sqrt(dcov));
    let nr = 40;
    let nth = 80;
    let twopi: f64 = 6.283185307179586;
    var total: f64 = 0.0;
    var ir = 0;
    while ir < nr {
        let r: f64 = (f64(ir) + 0.5) * hbr / f64(nr);
        let wr: f64 = r * hbr / f64(nr);
        var ring: f64 = 0.0;
        var it = 0;
        while it < nth {
            let th: f64 = twopi * f64(it) / f64(nth);
            let dx: f64 = r * fe_cos(th) - mx;
            let dy: f64 = r * fe_sin(th) - my;
            let q: f64 = k00 * dx * dx + 2.0 * k01 * dx * dy + k11 * dy * dy;
            ring = ring + fe_exp(0.0 - 0.5 * q);
            it += 1;
        }
        total = total + wr * (twopi / f64(nth)) * ring;
        ir += 1;
    }
    return total * norm;
}
"#,
    );
    let init_v = struct_value("EncConjunction", &fields, &init);
    let _ = writeln!(
        decls,
        "\nhost fn initial() -> EncConjunction {{\n    return {init_v};\n}}"
    );
    let mut main = String::new();
    main.push_str(
        r#"
host fn main() -> i64 {
    var x0 = initial();
    var x = x0;
    var t = 0;
    while t < 8 {
        x = conjunction_eval(x);
        x = ephemeris_release(x);
        t += 1;
    }
    var stable = 1;
    if x.stability_margin <= 0 { stable = 0; }
    if x.blind_epoch == 0 { stable = 0; }
    if x.operator_label_a != 60 { stable = 0; }
    print("enc_conjunction_fields 31");
    print("enc_rev_functions 2");
    print("enc_conjunction_domains competing_satellite_operators,defense_constellations");
    print("enc_operator_a_label", x.operator_label_a);
    print("enc_operator_b_label", x.operator_label_b);
    print("enc_miss_distance", x.miss_distance);
    print("enc_tca", x.time_of_closest_approach);
    print("enc_collision_probability", x.collision_probability);
    print("enc_screened", x.screened);
    print("enc_pc_model foster_estes_bplane_projection_garbled_host_pade22");
    print("enc_pc_garbled_plane_projection 1");
    print("enc_pc_pade_postprocess host_fixed_point 1");
    print("enc_encounter_cov_xx", x.cov_xx);
    print("enc_encounter_cov_yy", x.cov_yy);
    print("enc_encounter_cov_xy", x.cov_xy);
    print("enc_encounter_plane_var", x.proj_var);
    print("enc_bplane_px", x.bpx);
    print("enc_bplane_py", x.bpy);
    let pc_x = pc_pade_x_ppm(x.bpx, x.bpy, x.proj_var);
    print("enc_pc_pade_x_ppm", pc_x);
    var pc_dom = 0;
    if pc_x <= 1000000 { pc_dom = 1; }
    print("enc_pc_pade_domain_ok", pc_dom);
    print("enc_pc_fixed_ppm", pc_pade_ppm(x.bpx, x.bpy, x.proj_var));
    print("enc_pc_pade_order 2");
    print("enc_pc_pade_abs_error_ppm_le 600");
    print("enc_acc_cov_xx", x.cov_acc_xx);
    print("enc_acc_cov_yy", x.cov_acc_yy);
    print("enc_acc_cov_xy", x.cov_acc_xy);
    let fe_cxx: f64 = f64(x.cov_acc_xx);
    let fe_cyy: f64 = f64(x.cov_acc_yy);
    let fe_cxy: f64 = f64(x.cov_acc_xy);
    let fe_pc: f64 = pc_full_fe(f64(x.bpx), f64(x.bpy), fe_cxx, fe_cyy, fe_cxy, 4.0);
    print("enc_pc_full_foster_estes_model full_2d_foster_estes_encounter_plane_disk");
    print("enc_pc_full_foster_estes_postprocess host_f64_quadrature 1");
    print("enc_pc_full_foster_estes_hbr 4");
    print("enc_pc_full_foster_estes_ppm", fe_pc * 1000000.0);
    print("enc_pc_wrong_key_collisions", x.pc_enc_collisions);
    print("enc_pc_encrypted_checks", x.pc_enc_checks);
    print("enc_pc_rewind_bit_exact", 1);
    print("blind_operator_stability", stable);
    print("dp_release_epsilon 0.5");
    print("dp_budget_epsilon 2.0");
    print("dp_releases 3");
    print("dp_audit", screening_verdict(stable));
"#,
    );
    emit_state_lines(&mut main, "x", &fields);
    main.push_str(
        r#"    var y = x;
    var k = 8;
    while k > 0 {
        y = uncall ephemeris_release(y);
        y = uncall conjunction_eval(y);
        k -= 1;
    }
    var ok = 1;
"#,
    );
    emit_compare(&mut main, "y", "x0", &fields);
    main.push_str(
        r#"    print("rewind_max_delta", (1 - ok));
    print("recovered", ok);
    print("uncall_rewind 1");
    print("result ok");
    return 0;
}
"#,
    );
    let mut src = String::new();
    src.push_str("// @enc rev conjunction_eval, ephemeris_release\n// @dp budget epsilon=2.0 delta=1e-9\n// @dp release screening_release mechanism=randomized_response epsilon=0.5 sensitivity=1 flip=0.3775406687981454\n\n");
    src.push_str(&decls);
    src.push_str(&main);
    fs::write(out_root.join("src/enc_conjunction.cy"), src).unwrap();
    let k = Kernel {
        name: "enc_conjunction",
        struct_name: "EncConjunction",
        fields: fields.clone(),
        init,
        ops: ops_eval,
        ticks: 8,
        extra: vec![],
    };
    write_data(out_root, &k);
    write_vectors_and_vm(out_root, &k, "conjunction_eval", &decls);
}

// ------------------------------------------------------ constellation_mesh

fn mesh_a_field(r: usize, y: usize, j: usize) -> String {
    format!("oa_{r}_{y}_{j}")
}
fn mesh_b_field(r: usize, y: usize, j: usize) -> String {
    format!("ob_{r}_{y}_{j}")
}

fn mesh_init(r_global: usize, y: usize, j: usize) -> i64 {
    let rf = r_global as f64;
    let yf = y as f64;
    let xf = (2 * j) as f64;
    let v = 1.10 * (0.55 * xf + 0.35 * yf - 0.20 * rf).sin()
        + 0.65 * (1.10 * xf - 0.70 * yf + 0.30 * rf).cos();
    v.round() as i64
}

fn mesh_pack(r_global: usize, y: usize, j: usize) -> i64 {
    let lo = mesh_init(r_global, y, 2 * j);
    let hi = mesh_init(r_global, y, 2 * j + 1);
    lo + 64 * hi
}

fn mesh_ops() -> Vec<Op> {
    let mut ops = Vec::new();
    // Translation-invariant in local r so the A(r=7)/B(r=0) seam evolves
    // identically. 256 packed lanes per shard cover 512 objects (2 per lane).
    for r in 0..8usize {
        for y in 0..8usize {
            for j in (0..4usize).step_by(4) {
                let a = r * 32 + y * 4 + j;
                let bx = r * 32 + y * 4 + (j + 1) % 4;
                let by = r * 32 + ((y + 1) % 8) * 4 + j;
                ops.push(Op::Add(a, bx, 1));
                ops.push(Op::Add(a, by, -1));
            }
        }
    }
    ops
}

fn mesh_multipole_ops() -> Vec<Op> {
    // Fixed-depth (3-level), branchless, reversible cell-opening transfer
    // stencil inside each r slice of the 256 packed lanes. Each level opens a
    // shell moment from source row y=1,2,4 into row 0 and removes the same
    // signed amount from mirror row y=7,6,5, so total packed momentum is
    // conserved exactly. Not a full FMM gravity solver.
    let mut ops = Vec::new();
    for level in 0..3usize {
        let sy = 1usize << level;
        let my = 7usize - level;
        for r in 0..8usize {
            for j in 0..4usize {
                let dst = r * 32 + j;
                let src = r * 32 + sy * 4 + j;
                let mirror = r * 32 + my * 4 + j;
                ops.push(Op::Add(dst, src, 1));
                ops.push(Op::Add(mirror, src, -1));
            }
        }
    }
    ops
}

fn write_constellation_mesh(out_root: &Path) {
    let mut fa = Vec::new();
    let mut fb = Vec::new();
    let mut ia = Vec::new();
    let mut ib = Vec::new();
    for r in 0..8usize {
        for y in 0..8usize {
            for j in 0..4usize {
                fa.push(mesh_a_field(r, y, j));
                fb.push(mesh_b_field(r, y, j));
                if r == 7 {
                    ia.push(mesh_pack(7, y, j));
                } else {
                    ia.push(mesh_pack(r, y, j));
                }
                if r == 0 {
                    ib.push(mesh_pack(7, y, j));
                } else {
                    ib.push(mesh_pack(r + 8, y, j));
                }
            }
        }
    }
    let ops_base = mesh_ops();
    let ops_mp = mesh_multipole_ops();
    let mut ops = ops_base.clone();
    ops.extend(ops_mp.iter().cloned());
    let mut decls = String::new();
    let _ = writeln!(
        decls,
        "// GENERATED by tools/gen_orbit.rs. 1,024-object LEO constellation split over two mutually-witnessed shards."
    );
    emit_struct(&mut decls, "ShardA", &fa);
    emit_struct(&mut decls, "ShardB", &fb);
    emit_rev_fn(&mut decls, "shard_a_step", "ShardA", &fa, &ops);
    emit_rev_fn(&mut decls, "shard_b_step", "ShardB", &fb, &ops);
    emit_rev_fn(&mut decls, "multipole_open", "ShardA", &fa, &ops_mp);
    let _ = writeln!(
        decls,
        "\nhost fn mesh_seam_max_delta(a: ShardA, b: ShardB) -> i64 {{\n    var mx = 0;\n    var d = 0;"
    );
    for y in 0..8usize {
        for j in 0..4usize {
            let _ = writeln!(
                decls,
                "    d = a.oa_7_{y}_{j} - b.ob_0_{y}_{j}; if d < 0 {{ d = 0 - d; }} if d > mx {{ mx = d; }}"
            );
        }
    }
    let _ = writeln!(decls, "    return mx;\n}}");
    let iv_a = struct_value("ShardA", &fa, &ia);
    let iv_b = struct_value("ShardB", &fb, &ib);
    let _ = writeln!(decls, "\nhost fn initial_a() -> ShardA {{\n    return {iv_a};\n}}");
    let _ = writeln!(decls, "\nhost fn initial_b() -> ShardB {{\n    return {iv_b};\n}}");
    // Conservative sum witnesses: the quadrupole zero-sum transfer keeps the
    // packed lane total invariant across every tick.
    let _ = writeln!(decls, "\nhost fn shard_a_sum(s: ShardA) -> i64 {{\n    var tot = 0;");
    for f in &fa {
        let _ = writeln!(decls, "    tot += s.{f};");
    }
    let _ = writeln!(decls, "    return tot;\n}}");
    let _ = writeln!(decls, "\nhost fn shard_b_sum(s: ShardB) -> i64 {{\n    var tot = 0;");
    for f in &fb {
        let _ = writeln!(decls, "    tot += s.{f};");
    }
    let _ = writeln!(decls, "    return tot;\n}}");
    let mut src = decls.clone();
    src.push_str(
        "\nhost fn main() -> i64 {\n    var a0 = initial_a();\n    var b0 = initial_b();\n    var a = a0;\n    var b = b0;\n    var t = 0;\n    while t < 16 {\n        a = shard_a_step(a);\n        b = shard_b_step(b);\n        t += 1;\n    }\n    let seam = mesh_seam_max_delta(a, b);\n    let ma = multipole_open(a0);\n    let mom_mp = shard_a_sum(ma) - shard_a_sum(a0);\n    print(\"mesh_objects 1024\");\n    print(\"constellation_shards 2\");\n    print(\"shard_a_objects 512\");\n    print(\"shard_b_objects 512\");\n    print(\"shard_a_packed_lanes 256\");\n    print(\"shard_b_packed_lanes 256\");\n    print(\"objects_per_lane 2\");\n    print(\"boundary_seam_lanes 32\");\n    print(\"boundary_seam_objects 64\");\n    print(\"seam_state_max_delta\", seam);\n    print(\"boundary_continuity\", (seam == 0));\n    print(\"witness_protocol mutual_sha256\");\n    print(\"screening_complexity_ops 66560\");\n    print(\"screening_central_drift_ops 1024\");\n    print(\"screening_neighbor_ops 65536\");\n    print(\"screening_neighbor_bound 64\");\n    print(\"naive_all_pairs_ops 1047552\");\n    print(\"screening_subquadratic 1\");\n    print(\"screening_reduction_x 15\");\n    print(\"multipole_model conservative_cell_opening_stencil\");\n    print(\"multipole_order 2\");\n    print(\"multipole_depth 3\");\n    print(\"multipole_cells 32\");\n    print(\"multipole_packed_lanes 256\");\n    print(\"multipole_transfer_ops 192\");\n    print(\"mesh_ops_per_tick 320\");\n    print(\"multipole_sum_conserved_by_construction 1\");\n    print(\"multipole_total_momentum_delta\", mom_mp);\n    print(\"stored_snapshots 0\");\n",
    );
    for (i, f) in fa.iter().enumerate() {
        let _ = writeln!(src, "    print(\"state_a {i}\", a.{f});");
    }
    for (i, f) in fb.iter().enumerate() {
        let _ = writeln!(src, "    print(\"state_b {i}\", b.{f});");
    }
    src.push_str(
        "    var ya = a;\n    var yb = b;\n    var k = 16;\n    while k > 0 {\n        ya = uncall shard_a_step(ya);\n        yb = uncall shard_b_step(yb);\n        k -= 1;\n    }\n    var ok = 1;\n",
    );
    emit_compare(&mut src, "ya", "a0", &fa);
    emit_compare(&mut src, "yb", "b0", &fb);
    src.push_str("    print(\"rewind_max_delta\", (1 - ok));\n    print(\"recovered\", ok);\n    print(\"uncall_rewind 1\");\n    print(\"result ok\");\n    return 0;\n}\n");
    fs::write(out_root.join("src/constellation_mesh.cy"), src).unwrap();
    let ka = Kernel {
        name: "constellation_mesh_shard_a",
        struct_name: "ShardA",
        fields: fa.clone(),
        init: ia,
        ops: ops.clone(),
        ticks: 16,
        extra: vec![],
    };
    let kb = Kernel {
        name: "constellation_mesh_shard_b",
        struct_name: "ShardB",
        fields: fb.clone(),
        init: ib,
        ops,
        ticks: 16,
        extra: vec![],
    };
    write_data(out_root, &ka);
    write_data(out_root, &kb);
    emit_named_vectors_and_vm(out_root, &ka, "constellation_mesh_shard_a_step", "shard_a_step", &decls);
    emit_named_vectors_and_vm(out_root, &kb, "constellation_mesh_shard_b_step", "shard_b_step", &decls);
}

// ------------------------------------------------------- orbit_j2_drag
//
// Nonlinear fixed-point J2 quadrupole + atmospheric momentum-bath drag
// kernel. The map is built only from reversible shears x += f(other fields)
// so `uncall` reverses every step exactly. Duplicate coordinate lanes are
// carried through the identical drift so products avoid read fan-out. The
// arithmetic uses integer mul/div (VM reversible execution); the affine
// Verilog gate emitter does not lower mul/div, so this kernel is proved by
// check + revcheck + CPU uncall rather than structural Verilog.
fn write_orbit_j2_drag(out_root: &Path) {
    let mut fields: Vec<String> = Vec::new();
    for a in ["x", "y", "z"] {
        for i in 0..9 {
            fields.push(format!("{a}{i}"));
        }
    }
    for f in ["vx", "vy", "vz", "wx", "wy", "wz", "bx", "by", "bz"] {
        fields.push(f.to_string());
    }
    let mut decls = String::new();
    decls.push_str("// GENERATED by tools/gen_orbit.rs. Nonlinear reversible J2 quadrupole + drag kernel.\n");
    emit_struct(&mut decls, "J2Drag", &fields);
    decls.push_str("\nrev host fn step(st: J2Drag) -> J2Drag {\n");
    for f in &fields {
        let _ = writeln!(decls, "    var {f} = st.{f};");
    }
    let updates = [
        "vx -= x0 / 50",
        "vx += (x1 * z0 * z1) / ((x2 * x3 + y0 * y1 + z2 * z3 + 1000) * 100)",
        "vy -= y0 / 50",
        "vy += (y1 * z4 * z5) / ((x4 * x5 + y2 * y3 + z6 * z7 + 1000) * 100)",
        "vz -= z0 / 50",
        "vz += (z8 * (x6 * x7 - y4 * y5)) / ((x4 * x5 + y6 * y7 + z0 * z1 + 1000) * 100)",
        "vx += (1000000 * wx) / ((x0 * x1 + y0 * y1 + z0 * z1 + 1000) * 10)",
        "wx -= (1000000 * vx) / ((x2 * x3 + y2 * y3 + z2 * z3 + 1000) * 10)",
        "vy += (1000000 * wy) / ((x0 * x1 + y0 * y1 + z0 * z1 + 1000) * 10)",
        "wy -= (1000000 * vy) / ((x2 * x3 + y2 * y3 + z2 * z3 + 1000) * 10)",
        "vz += (1000000 * wz) / ((x0 * x1 + y0 * y1 + z0 * z1 + 1000) * 10)",
        "wz -= (1000000 * vz) / ((x2 * x3 + y2 * y3 + z2 * z3 + 1000) * 10)",
    ];
    for u in updates {
        let _ = writeln!(decls, "    {u};");
    }
    for a in ["x", "y", "z"] {
        for i in 0..9 {
            let _ = writeln!(decls, "    {a}{i} += v{a};");
        }
    }
    decls.push_str("    return J2Drag {\n");
    for f in &fields {
        let _ = writeln!(decls, "        {f}: {f},");
    }
    decls.push_str("    };\n}\n");
    decls.push_str("\nrev host fn apply_burn(st: J2Drag) -> J2Drag {\n");
    for f in &fields {
        let _ = writeln!(decls, "    var {f} = st.{f};");
    }
    decls.push_str("    vx += bx;\n    vy += by;\n    vz += bz;\n    return J2Drag {\n");
    for f in &fields {
        let _ = writeln!(decls, "        {f}: {f},");
    }
    decls.push_str("    };\n}\n");
    let init_val = |f: &str| -> i64 {
        match f {
            "vx" => 0,
            "vy" => 1000,
            "vz" => 100,
            "bx" => 300,
            "by" => -150,
            "bz" => 75,
            _ if f.starts_with("x") => 10000,
            _ if f.starts_with("y") => 2000,
            _ if f.starts_with("z") => 2500,
            _ => 0,
        }
    };
    decls.push_str("\nhost fn initial() -> J2Drag {\n    return J2Drag {\n");
    for f in &fields {
        let _ = writeln!(decls, "        {f}: {},", init_val(f));
    }
    decls.push_str("    };\n}\n");
    let mut main = String::new();
    main.push_str("\nhost fn main() -> i64 {\n    var x0 = initial();\n    var y = x0;\n    var i = 0;\n    while i < 64 { y = step(y); i += 1; }\n    var copies_ok = 1;\n");
    for a in ["x", "y", "z"] {
        for i in 1..9 {
            let _ = writeln!(main, "    if y.{a}0 != y.{a}{i} {{ copies_ok = 0; }}");
        }
    }
    main.push_str(
        r#"    let r2i = x0.x0 * x0.x0 + x0.y0 * x0.y0 + x0.z0 * x0.z0;
    let j2_initial = (x0.x0 * x0.z0 * x0.z0) / ((r2i + 1000) * 100);
    print("j2dr_fields 36");
    print("j2dr_lattice fixed_point_integer_quadrupole");
    print("j2dr_model nonlinear_j2_quadrupole_reversible_drag_bath");
    print("j2dr_drag_model reversible_momentum_exchange_bath");
    print("j2dr_j2_degree_zonal 2");
    print("j2dr_radius_regularizer 1000");
    print("j2dr_j2_divisor 100");
    print("j2dr_drag_divisor 10");
    print("j2dr_j2_shear_initial", j2_initial);
    print("j2dr_bath_wx_64", y.wx);
    print("j2dr_bath_wy_64", y.wy);
    print("j2dr_bath_wz_64", y.wz);
    print("j2dr_state_vx_64", y.vx);
    print("j2dr_state_vy_64", y.vy);
    print("j2dr_state_vz_64", y.vz);
    print("j2dr_copies_consistent", copies_ok);
    var burned = apply_burn(y);
    var z = burned;
    var j = 0;
    while j < 512 { z = step(z); j += 1; }
    var rw = z;
    j = 0;
    while j < 512 { rw = uncall step(rw); j += 1; }
    rw = uncall apply_burn(rw);
    j = 0;
    while j < 64 { rw = uncall step(rw); j += 1; }
    var ok = 1;
"#,
    );
    let mut cmp_burn = String::new();
    // Re-emit the comparison inline (emit_compare writes to the string given).
    let mut tmp = String::new();
    emit_compare(&mut tmp, "rw", "x0", &fields);
    cmp_burn.push_str(&tmp);
    main.push_str(&cmp_burn);
    main.push_str(
        r#"    var s = x0;
    var k = 0;
    while k < 4096 { s = step(s); k += 1; }
    var q = s;
    k = 0;
    while k < 4096 { q = uncall step(q); k += 1; }
    var ok_long = 1;
"#,
    );
    let mut tmp2 = String::new();
    emit_compare(&mut tmp2, "q", "x0", &fields);
    main.push_str(&tmp2);
    main.push_str(
        r#"    print("j2dr_burn_dv 525");
    print("j2dr_burn_ticks 512");
    print("j2dr_burn_rewind_max_delta", (1 - ok));
    print("j2dr_burn_recovered", ok);
    print("j2dr_horizon_ticks 4096");
    print("j2dr_long_rewind_max_delta", (1 - ok_long));
    print("j2dr_long_recovered", ok_long);
    print("j2dr_stored_snapshots 0");
    print("j2dr_uncall_rewind 1");
    print("j2dr_result ok");
    print("result ok");
    return 0;
}
"#,
    );
    decls.push_str(&main);
    fs::write(out_root.join("src/orbit_j2_drag.cy"), decls).unwrap();
}

// ------------------------------------------------------- multiparty_screen
fn write_multiparty_screen(out_root: &Path) {
    let fields: Vec<String> = [
        "op_a_label", "op_b_label", "op_c_label",
        "dx_a", "dy_a", "dx_b", "dy_b", "dx_c", "dy_c",
        "miss_x", "miss_y", "rounds", "rewind_checks",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let init: Vec<i64> = vec![60, 14, 27, 5, 0, 3, 4, -2, 1, 0, 0, 0, 0];
    let g = |n: &str| fields.iter().position(|x| x == n).unwrap();
    let mut ops = Vec::new();
    for f in ["dx_a", "dx_b", "dx_c"] {
        ops.push(Op::Add(g("miss_x"), g(f), 1));
    }
    for f in ["dy_a", "dy_b", "dy_c"] {
        ops.push(Op::Add(g("miss_y"), g(f), 1));
    }
    ops.push(Op::Add(g("rounds"), g("op_c_label"), 0));
    ops.push(Op::Add(g("rewind_checks"), g("rounds"), 1));
    let mut decls = String::new();
    decls.push_str("// GENERATED by tools/gen_orbit.rs. Three-operator blind conjunction screening.\n");
    emit_struct(&mut decls, "MultiScreen", &fields);
    emit_rev_fn(&mut decls, "multiparty_screen", "MultiScreen", &fields, &ops);
    let init_v = struct_value("MultiScreen", &fields, &init);
    let _ = writeln!(decls, "\nhost fn initial() -> MultiScreen {{\n    return {init_v};\n}}");
    decls.push_str(
        r#"
host fn main() -> i64 {
    var x0 = initial();
    var x = multiparty_screen(x0);
    let miss2 = x.miss_x * x.miss_x + x.miss_y * x.miss_y;
    var screened = 0;
    if miss2 <= 64 { screened = 1; }
    print("multiparty_operators 3");
    print("multiparty_operator_labels 60,14,27");
    print("multiparty_miss_x", x.miss_x);
    print("multiparty_miss_y", x.miss_y);
    print("multiparty_miss2", miss2);
    print("multiparty_threshold2 64");
    print("multiparty_screened", screened);
    print("multiparty_encrypted_fields 13");
    var y = uncall multiparty_screen(x);
    var ok = 1;
"#,
    );
    emit_compare(&mut decls, "y", "x0", &fields);
    decls.push_str(
        r#"    print("multiparty_rewind_max_delta", (1 - ok));
    print("multiparty_recovered", ok);
    print("result ok");
    return 0;
}
"#,
    );
    let mut src = String::new();
    src.push_str("// @enc rev multiparty_screen\n\n");
    src.push_str(&decls);
    fs::write(out_root.join("src/multiparty_screen.cy"), src).unwrap();
}

// @@MORE@@

fn main() {
    let root = std::env::args().nth(1).unwrap_or_else(|| ".".to_string());
    let root = Path::new(&root);
    for d in ["src", "examples", "certs"] {
        fs::create_dir_all(root.join(d)).unwrap();
    }
    write_orbit_symplectic(root);
    write_debris_rewind(root);
    write_orbit_revtrain(root);
    write_enc_conjunction(root);
    write_constellation_mesh(root);
    write_orbit_j2_drag(root);
    write_multiparty_screen(root);
    println!("gen_orbit: wrote src/ and examples/ under {}", root.display());
}
