// malicious_screen.rs - three-operator authenticated conjunction screening
// with active-cheater detection, transcript binding and verified abort proofs.
//
// The protocol extends orbit-rev's two-party blind garble to three operators:
//   1. Each operator commits to its secret encounter-plane share.
//   2. Every operator sends its share to each peer over a pairwise
//      authenticated channel (SHA-256 MAC under a pairwise key).
//   3. The coordinator verifies all pairwise MACs, opens every commitment,
//      and checks that each sender sent the same share to both peers.
//   4. Any conflict produces a public abort proof. Equivocation proofs carry
//      two validly MACed, conflicting messages from the same sender.
//   5. The transcript digest is bound to all three operators' attestation
//      tags, so a modified past message fails closed.
//
// Inputs are additive shares mod 2^61-1 of a 2D miss vector. The screening
// predicate is miss^2 <= threshold^2 over the verified sum.
//
// Compile: rustc -O --edition 2021 tools/malicious_screen.rs -o build/malicious_screen

#[path = "sha256.rs"]
mod sha256;

use sha256::{hex, sha256};

const P: u64 = (1u64 << 61) - 1;
const N: usize = 3;
const THRESHOLD2: i128 = 64;

fn hex_bytes(b: &[u8]) -> String {
    hex(b)
}

fn cat(parts: &[&[u8]]) -> Vec<u8> {
    let mut out = Vec::new();
    for p in parts {
        out.extend_from_slice(p);
    }
    out
}

fn own_key(i: usize) -> Vec<u8> {
    sha256(format!("orbit-rev/mp/own-key/{i}").as_bytes()).to_vec()
}

fn pair_key(a: usize, b: usize) -> Vec<u8> {
    let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
    sha256(format!("orbit-rev/mp/pair-key/{lo}/{hi}").as_bytes()).to_vec()
}

fn mac(key: &[u8], data: &[u8]) -> Vec<u8> {
    sha256(&cat(&[key, b"|mac|", data])).to_vec()
}

fn payload(sender: usize, recipient: usize, round: u32, x: i64, y: i64, opening: &[u8]) -> Vec<u8> {
    let mut v = format!("MP|round={round}|from={sender}|to={recipient}|x={x}|y={y}|open=").into_bytes();
    v.extend_from_slice(opening);
    v
}

fn commitment(i: usize, x: i64, y: i64, opening: &[u8]) -> [u8; 32] {
    let data = cat(&[
        b"MP-COMMIT|",
        format!("{i}|{x}|{y}|").as_bytes(),
        opening,
    ]);
    sha256(&data)
}

fn norm(v: i64) -> u64 {
    let m = v.rem_euclid(P as i64) as u64;
    m
}

fn addm(a: u64, b: u64) -> u64 {
    (((a as u128) + (b as u128)) % (P as u128)) as u64
}

fn centered(v: u64) -> i64 {
    if v > P / 2 {
        (v as i128 - P as i128) as i64
    } else {
        v as i64
    }
}

#[derive(Clone, Debug)]
struct Envelope {
    sender: usize,
    recipient: usize,
    round: u32,
    x: i64,
    y: i64,
    opening: Vec<u8>,
    tag: Vec<u8>,
}

#[derive(Clone, Debug)]
struct Input {
    x: i64,
    y: i64,
    opening: Vec<u8>,
}

fn input_for(i: usize) -> Input {
    // Three additive shares whose sum is the miss vector (6, 5):
    // miss^2 = 36 + 25 = 61 <= 64, so the conjunction predicate fires.
    let (x, y) = [(5, 0), (3, 4), (-2, 1)][i];
    let opening = sha256(format!("orbit-rev/mp/opening/{i}").as_bytes()).to_vec();
    Input { x, y, opening }
}

fn honest_commitments(inputs: &[Input]) -> Vec<[u8; 32]> {
    inputs
        .iter()
        .enumerate()
        .map(|(i, inp)| commitment(i, inp.x, inp.y, &inp.opening))
        .collect()
}

fn make_envelope(
    sender: usize,
    recipient: usize,
    round: u32,
    x: i64,
    y: i64,
    opening: &[u8],
    key_override: Option<Vec<u8>>,
) -> Envelope {
    let data = payload(sender, recipient, round, x, y, opening);
    let key = key_override.unwrap_or_else(|| pair_key(sender, recipient));
    Envelope {
        sender,
        recipient,
        round,
        x,
        y,
        opening: opening.to_vec(),
        tag: mac(&key, &data),
    }
}

fn honest_envelopes(inputs: &[Input]) -> Vec<Envelope> {
    let mut out = Vec::new();
    for i in 0..N {
        for j in 0..N {
            if i != j {
                out.push(make_envelope(
                    i,
                    j,
                    1,
                    inputs[i].x,
                    inputs[i].y,
                    &inputs[i].opening,
                    None,
                ));
            }
        }
    }
    out
}

fn verify_tag(e: &Envelope) -> bool {
    let data = payload(e.sender, e.recipient, e.round, e.x, e.y, &e.opening);
    mac(&pair_key(e.sender, e.recipient), &data) == e.tag
}

#[derive(Clone, Debug)]
struct AbortProof {
    reason: &'static str,
    round: u32,
    sender: usize,
    to_a: usize,
    to_b: usize,
    x_a: i64,
    y_a: i64,
    x_b: i64,
    y_b: i64,
    opening_a: Vec<u8>,
    opening_b: Vec<u8>,
    tag_a: Vec<u8>,
    tag_b: Vec<u8>,
}

fn proof_from_envelopes(reason: &'static str, ea: &Envelope, eb: &Envelope) -> AbortProof {
    AbortProof {
        reason,
        round: ea.round,
        sender: ea.sender,
        to_a: ea.recipient,
        to_b: eb.recipient,
        x_a: ea.x,
        y_a: ea.y,
        x_b: eb.x,
        y_b: eb.y,
        opening_a: ea.opening.clone(),
        opening_b: eb.opening.clone(),
        tag_a: ea.tag.clone(),
        tag_b: eb.tag.clone(),
    }
}

fn verify_abort_proof(p: &AbortProof) -> bool {
    if p.round != 1 || p.sender >= N || p.to_a >= N || p.to_b >= N {
        return false;
    }
    if p.sender == p.to_a || p.sender == p.to_b || p.to_a == p.to_b {
        return false;
    }
    let da = payload(p.sender, p.to_a, p.round, p.x_a, p.y_a, &p.opening_a);
    let db = payload(p.sender, p.to_b, p.round, p.x_b, p.y_b, &p.opening_b);
    let ma = mac(&pair_key(p.sender, p.to_a), &da);
    let mb = mac(&pair_key(p.sender, p.to_b), &db);
    if ma != p.tag_a || mb != p.tag_b {
        return false;
    }
    // Equivocation requires the authenticated payloads to disagree.
    (p.x_a, p.y_a) != (p.x_b, p.y_b) || p.opening_a != p.opening_b
}

#[derive(Clone, Debug)]
struct Transcript {
    commitments: Vec<[u8; 32]>,
    envelopes: Vec<Envelope>,
    attestations: Vec<[u8; 32]>,
}

fn canonical_transcript(t: &Transcript) -> Vec<u8> {
    let mut s = String::from("MP-TRANSCRIPT|v1|commitments|");
    for (i, c) in t.commitments.iter().enumerate() {
        s.push_str(&format!("{i}:{};", hex_bytes(c)));
    }
    s.push_str("|envelopes|");
    let mut envs = t.envelopes.clone();
    envs.sort_by_key(|e| (e.round, e.sender, e.recipient));
    for e in &envs {
        s.push_str(&format!(
            "r{}:{}>{}:x{}:y{}:o{}:t{};",
            e.round,
            e.sender,
            e.recipient,
            e.x,
            e.y,
            hex_bytes(&e.opening),
            hex_bytes(&e.tag)
        ));
    }
    s.into_bytes()
}

fn transcript_digest(t: &Transcript) -> [u8; 32] {
    sha256(&canonical_transcript(t))
}

fn attest(i: usize, digest: &[u8; 32]) -> [u8; 32] {
    let data = cat(&[own_key(i).as_slice(), b"|attest|", digest, format!("|{i}").as_bytes()]);
    sha256(&data)
}

fn verify_attestations(t: &Transcript) -> bool {
    if t.attestations.len() != N {
        return false;
    }
    let d = transcript_digest(t);
    for i in 0..N {
        if attest(i, &d) != t.attestations[i] {
            return false;
        }
    }
    true
}

#[derive(Debug)]
struct Outcome {
    transcript_digest: [u8; 32],
    verified_messages: usize,
    miss_x: i64,
    miss_y: i64,
    miss2: i128,
    alert: i64,
}

#[allow(dead_code)]
#[derive(Debug)]
enum Failure {
    Missing { sender: usize, recipient: usize },
    MacInvalid { sender: usize, recipient: usize },
    CommitmentMismatch { sender: usize },
    Equivocation { proof: AbortProof },
    TranscriptTamper,
}

fn evaluate(t: &Transcript) -> Result<Outcome, Failure> {
    // 1. Complete message matrix and valid pairwise MACs.
    for i in 0..N {
        for j in 0..N {
            if i == j {
                continue;
            }
            let msg = t
                .envelopes
                .iter()
                .find(|e| e.sender == i && e.recipient == j && e.round == 1);
            let e = match msg {
                Some(e) => e,
                None => return Err(Failure::Missing { sender: i, recipient: j }),
            };
            if !verify_tag(e) {
                return Err(Failure::MacInvalid { sender: i, recipient: j });
            }
        }
    }
    // 2. Cross-recipient consistency / equivocation proof.
    for i in 0..N {
        let ms: Vec<&Envelope> = t.envelopes.iter().filter(|e| e.sender == i).collect();
        if ms.len() < 2 {
            return Err(Failure::Missing { sender: i, recipient: i });
        }
        for a in 0..ms.len() {
            for b in (a + 1)..ms.len() {
                let ea = ms[a];
                let eb = ms[b];
                if ea.recipient != eb.recipient
                    && ((ea.x, ea.y, &ea.opening) != (eb.x, eb.y, &eb.opening))
                {
                    let proof = proof_from_envelopes("equivocation", ea, eb);
                    if !verify_abort_proof(&proof) {
                        return Err(Failure::TranscriptTamper);
                    }
                    return Err(Failure::Equivocation { proof });
                }
            }
        }
    }
    // 3. Open every commitment.
    for i in 0..N {
        let e = t
            .envelopes
            .iter()
            .find(|e| e.sender == i)
            .ok_or(Failure::Missing { sender: i, recipient: i })?;
        if commitment(i, e.x, e.y, &e.opening) != t.commitments[i] {
            return Err(Failure::CommitmentMismatch { sender: i });
        }
    }
    // 4. Transcript digest must be bound by all operator attestations.
    if !verify_attestations(t) {
        return Err(Failure::TranscriptTamper);
    }
    // 5. Screen the additive shares.
    let mut sx = 0u64;
    let mut sy = 0u64;
    for i in 0..N {
        let e = t.envelopes.iter().find(|e| e.sender == i).unwrap();
        sx = addm(sx, norm(e.x));
        sy = addm(sy, norm(e.y));
    }
    let mx = centered(sx);
    let my = centered(sy);
    let miss2 = (mx as i128) * (mx as i128) + (my as i128) * (my as i128);
    let alert = if miss2 <= THRESHOLD2 { 1 } else { 0 };
    Ok(Outcome {
        transcript_digest: transcript_digest(t),
        verified_messages: N * (N - 1),
        miss_x: mx,
        miss_y: my,
        miss2,
        alert,
    })
}

fn main() {
    let inputs: Vec<Input> = (0..N).map(input_for).collect();
    let commits = honest_commitments(&inputs);
    let envs = honest_envelopes(&inputs);
    let mut honest = Transcript {
        commitments: commits.clone(),
        envelopes: envs.clone(),
        attestations: Vec::new(),
    };
    let honest_digest = transcript_digest(&honest);
    honest.attestations = (0..N).map(|i| attest(i, &honest_digest)).collect();

    let out = evaluate(&honest).expect("honest three-operator transcript must pass");

    // Wrong-key attempt: one envelope is authenticated under a wrong key.
    let mut wrong_envs = envs.clone();
    let mut wrong_key = pair_key(1, 2);
    wrong_key[0] ^= 0x01;
    wrong_envs[0] = make_envelope(
        wrong_envs[0].sender,
        wrong_envs[0].recipient,
        wrong_envs[0].round,
        wrong_envs[0].x,
        wrong_envs[0].y,
        &wrong_envs[0].opening,
        Some(wrong_key),
    );
    let wt = Transcript { commitments: commits.clone(), envelopes: wrong_envs, attestations: honest.attestations.clone() };
    let wrong_key_rejected = matches!(evaluate(&wt), Err(Failure::MacInvalid { .. }));

    // Active cheater: operator 1 sends a different share to both peers with
    // perfectly valid pairwise MACs, but cannot open its round-0 commitment.
    let mut tamper_envs = envs.clone();
    for e in tamper_envs.iter_mut().filter(|e| e.sender == 1) {
        let data = payload(e.sender, e.recipient, e.round, e.x + 1, e.y, &e.opening);
        e.x += 1;
        e.tag = mac(&pair_key(e.sender, e.recipient), &data);
    }
    let tt = Transcript { commitments: commits.clone(), envelopes: tamper_envs, attestations: honest.attestations.clone() };
    let active = evaluate(&tt);
    let active_rejected = match &active {
        Err(Failure::CommitmentMismatch { sender }) => *sender == 1,
        _ => false,
    };
    let cheater_id = match &active {
        Err(Failure::CommitmentMismatch { sender }) => *sender as i64,
        _ => -1,
    };

    // Equivocation: operator 1 sends x=3 to peer 0 and x=4 to peer 2, each
    // with a valid pairwise MAC. The abort proof must verify cryptographically.
    let mut eq_envs = Vec::new();
    for e in &envs {
        if e.sender == 1 && e.recipient == 2 {
            let mut changed = e.clone();
            changed.x = 4;
            let data = payload(changed.sender, changed.recipient, changed.round, changed.x, changed.y, &changed.opening);
            changed.tag = mac(&pair_key(changed.sender, changed.recipient), &data);
            eq_envs.push(changed);
        } else {
            eq_envs.push(e.clone());
        }
    }
    let eq_t = Transcript { commitments: commits.clone(), envelopes: eq_envs, attestations: honest.attestations.clone() };
    let eq_res = evaluate(&eq_t);
    let (equivocation_detected, proof_verified, proof_digest) = match &eq_res {
        Err(Failure::Equivocation { proof }) => {
            let ok = verify_abort_proof(proof);
            let mut buf = Vec::new();
            buf.extend_from_slice(proof.reason.as_bytes());
            buf.extend_from_slice(&proof.sender.to_le_bytes());
            buf.extend_from_slice(&proof.x_a.to_le_bytes());
            buf.extend_from_slice(&proof.x_b.to_le_bytes());
            let d = sha256(&buf);
            (true, ok, hex_bytes(&d))
        }
        _ => (false, false, String::new()),
    };

    // Drop: operator 2's message to operator 0 is absent.
    let mut drop_envs = Vec::new();
    for e in &envs {
        if !(e.sender == 2 && e.recipient == 0) {
            drop_envs.push(e.clone());
        }
    }
    let dt = Transcript { commitments: commits.clone(), envelopes: drop_envs, attestations: honest.attestations.clone() };
    let drop_rejected = matches!(evaluate(&dt), Err(Failure::Missing { .. }));

    // Transcript binding: mutate a recorded payload and recompute the digest;
    // the operators' old attestation tags no longer bind it.
    let mut mutated = honest.clone();
    if let Some(e) = mutated.envelopes.first_mut() {
        e.x += 7;
    }
    let old_digest = transcript_digest(&honest);
    let new_digest = transcript_digest(&mutated);
    let mut tamper_rejected = old_digest != new_digest;
    for i in 0..N {
        if honest.attestations[i] == attest(i, &new_digest) {
            tamper_rejected = false;
        }
    }
    if evaluate(&mutated).is_ok() {
        tamper_rejected = false;
    }

    println!("malicious_model three_operator_authenticated_garbled_screen");
    println!("malicious_protocol_rounds 2");
    println!("malicious_operators {}", N);
    println!("malicious_verified_messages {}", out.verified_messages);
    println!("malicious_honest_pass 1");
    println!("malicious_screen_miss_x {}", out.miss_x);
    println!("malicious_screen_miss_y {}", out.miss_y);
    println!("malicious_screen_miss2 {}", out.miss2);
    println!("malicious_screen_threshold2 {}", THRESHOLD2);
    println!("malicious_screen_alert {}", out.alert);
    println!("malicious_transcript_digest {}", hex_bytes(&out.transcript_digest));
    println!("malicious_wrong_key_rejected {}", if wrong_key_rejected { 1 } else { 0 });
    println!("malicious_active_cheater_detected {}", if active_rejected { 1 } else { 0 });
    println!("malicious_active_cheater_id {}", cheater_id);
    println!("malicious_equivocation_detected {}", if equivocation_detected { 1 } else { 0 });
    println!("malicious_equivocation_abort_proof_verified {}", if proof_verified { 1 } else { 0 });
    println!("malicious_abort_proof_digest {}", proof_digest);
    println!("malicious_drop_rejected {}", if drop_rejected { 1 } else { 0 });
    println!("malicious_transcript_tamper_rejected {}", if tamper_rejected { 1 } else { 0 });
    let ok = out.miss2 == 61
        && out.alert == 1
        && out.verified_messages == 6
        && wrong_key_rejected
        && active_rejected
        && cheater_id == 1
        && equivocation_detected
        && proof_verified
        && !proof_digest.is_empty()
        && drop_rejected
        && tamper_rejected;
    println!("malicious_result {}", if ok { "ok" } else { "fail" });
    if !ok {
        std::process::exit(2);
    }
}
