#!/usr/bin/env bash
source "$(dirname "$0")/lib.sh"
echo "== prove_certified_avoidance =="
for t in certified_avoidance; do
  [ -x "$ROOT/build/$t" ] || rustc -O --edition 2021 "$ROOT/tools/$t.rs" -o "$ROOT/build/$t"
done

"$ROOT/build/certified_avoidance" > "$ART/logs/certified_avoidance.log" 2>&1 || fail "certified_avoidance failed"
log="$ART/logs/certified_avoidance.log"
assert_line "$log" "certified_avoidance_model interval_branch_and_bound_nonlinear_j2"
assert_line "$log" "certified_avoidance_interval_rounding outward_ulp_next_up_next_down"
assert_line "$log" "certified_avoidance_dynamics 3d_nonlinear_two_body_j2_interval_rk4_eccentric"
assert_line "$log" "certified_avoidance_chief_a_km 6900.000"
assert_line "$log" "certified_avoidance_chief_eccentricity 0.010000"
assert_line "$log" "certified_avoidance_chief_inc_cos 0.600000"
assert_line "$log" "certified_avoidance_chief_inc_sin 0.800000"
assert_line "$log" "certified_avoidance_j2_term enabled"
assert_line "$log" "certified_avoidance_j2_coeff 0.00108262668"
assert_line "$log" "certified_avoidance_out_of_plane_state 1"
assert_line "$log" "certified_avoidance_exact_backend 120bit_dyadic_nonlinear_j2_rk4_squared_distance"
assert_line "$log" "certified_avoidance_clearance_threshold_m 1500.000"
assert_line "$log" "certified_avoidance_uncertainty_box x=0.300 y=0.300 z=0.300 vx=0.0030 vy=0.0030 vz=0.0030"
assert_line "$log" "certified_avoidance_plan_found 1"
assert_line "$log" "certified_avoidance_uncertainty_box_certified 1"
assert_line "$log" "certified_avoidance_nominal_only_rejected 1"
assert_line "$log" "certified_avoidance_exact_dyadic_plan_safe 1"
assert_line "$log" "certified_avoidance_exact_dyadic_nominal_only_unsafe 1"
assert_line "$log" "certified_avoidance_exact_dyadic_crosscheck 1"
assert_line "$log" "certified_avoidance_result ok"

thresh="$(awk '/^certified_avoidance_clearance_threshold_m /{print $2}' "$log")"
plan_ix="$(awk '/^certified_avoidance_plan_ix /{print $2}' "$log")"
plan_iy="$(awk '/^certified_avoidance_plan_iy /{print $2}' "$log")"
plan_iz="$(awk '/^certified_avoidance_plan_iz /{print $2}' "$log")"
dvx="$(awk '/^certified_avoidance_plan_dvx_m_s /{print $2}' "$log")"
dvy="$(awk '/^certified_avoidance_plan_dvy_m_s /{print $2}' "$log")"
dvz="$(awk '/^certified_avoidance_plan_dvz_m_s /{print $2}' "$log")"
dvn="$(awk '/^certified_avoidance_plan_dv_norm_m_s /{print $2}' "$log")"
plan_nom="$(awk '/^certified_avoidance_plan_nominal_min_clearance_m /{print $2}' "$log")"
min_clr="$(awk '/^certified_avoidance_min_clearance_m /{print $2}' "$log")"
boxes="$(awk '/^certified_avoidance_boxes_explored /{print $2}' "$log")"
pruned="$(awk '/^certified_avoidance_boxes_pruned /{print $2}' "$log")"
leaves="$(awk '/^certified_avoidance_leaves_checked /{print $2}' "$log")"
nom_ix="$(awk '/^certified_avoidance_nominal_only_burn_ix /{print $2}' "$log")"
nom_iy="$(awk '/^certified_avoidance_nominal_only_burn_iy /{print $2}' "$log")"
nom_iz="$(awk '/^certified_avoidance_nominal_only_burn_iz /{print $2}' "$log")"
nom_clear="$(awk '/^certified_avoidance_nominal_only_nominal_min_clearance_m /{print $2}' "$log")"
wit_tick="$(awk '/^certified_avoidance_nominal_only_witness_tick /{print $2}' "$log")"
wit_ub="$(awk '/^certified_avoidance_nominal_only_witness_upper_m /{print $2}' "$log")"
nom_boxes="$(awk '/^certified_avoidance_nominal_only_verifier_boxes /{print $2}' "$log")"
exact_lo="$(awk '/^certified_avoidance_exact_dyadic_plan_min_clearance_sq_km2_lo /{print $2}' "$log")"
exact_thr="$(awk '/^certified_avoidance_exact_dyadic_threshold_sq_km2 /{print $2}' "$log")"
exact_wit="$(awk '/^certified_avoidance_exact_dyadic_nominal_only_min_sq_km2_hi /{print $2}' "$log")"
for v in "$thresh" "$plan_ix" "$plan_iy" "$plan_iz" "$dvx" "$dvy" "$dvz" "$dvn" "$plan_nom" "$min_clr" "$boxes" "$pruned" "$leaves" "$nom_ix" "$nom_iy" "$nom_iz" "$nom_clear" "$wit_tick" "$wit_ub" "$nom_boxes" "$exact_lo" "$exact_thr" "$exact_wit"; do
  [ -n "$v" ] || fail "missing certified_avoidance numeric receipt"
done
awk -v v="$min_clr" -v t="$thresh" 'BEGIN{exit !(v >= t && v < 3000)}' || fail "min clearance out of range: $min_clr vs threshold $thresh"
awk -v v="$plan_nom" -v t="$thresh" 'BEGIN{exit !(v >= t)}' || fail "plan nominal clearance below threshold: $plan_nom"
awk -v v="$min_clr" -v n="$plan_nom" 'BEGIN{exit !(v <= n)}' || fail "certified clearance exceeds nominal clearance: $min_clr vs $plan_nom"
awk -v ix="$plan_ix" -v iy="$plan_iy" -v iz="$plan_iz" 'BEGIN{exit !(ix >= -10 && ix <= 10 && iy >= -10 && iy <= 10 && iz >= -4 && iz <= 4)}' || fail "plan indices outside burn box"
awk -v ix="$plan_ix" -v vx="$dvx" 'BEGIN{exit !(vx == ix*2)}' || fail "dvx mismatch: $dvx vs index $plan_ix"
awk -v iy="$plan_iy" -v vy="$dvy" 'BEGIN{exit !(vy == iy*2)}' || fail "dvy mismatch: $dvy vs index $plan_iy"
awk -v iz="$plan_iz" -v vz="$dvz" 'BEGIN{exit !(vz == iz*2)}' || fail "dvz mismatch: $dvz vs index $plan_iz"
awk -v v="$dvn" 'BEGIN{exit !(v > 0 && v <= 40)}' || fail "burn norm out of range: $dvn"
awk -v v="$boxes" 'BEGIN{exit !(v > 0)}' || fail "no branch-and-bound boxes explored"
awk -v v="$pruned" 'BEGIN{exit !(v >= 0)}' || fail "bad pruned count: $pruned"
awk -v v="$leaves" 'BEGIN{exit !(v > 0)}' || fail "no burn leaves checked"
[ "$nom_ix" != "$plan_ix" -o "$nom_iy" != "$plan_iy" -o "$nom_iz" != "$plan_iz" ] || fail "nominal-only plan equals certified plan"
awk -v v="$nom_clear" -v t="$thresh" 'BEGIN{exit !(v >= t)}' || fail "nominal-only center does not clear threshold: $nom_clear"
awk -v v="$wit_ub" -v t="$thresh" 'BEGIN{exit !(v < t)}' || fail "nominal-only uncertainty witness is not below threshold: $wit_ub"
awk -v v="$wit_tick" 'BEGIN{exit !(v >= 0 && v < 61)}' || fail "witness tick out of horizon: $wit_tick"
awk -v v="$nom_boxes" 'BEGIN{exit !(v > 0)}' || fail "nominal-only verifier boxes not counted"
awk -v v="$exact_lo" -v t="$exact_thr" 'BEGIN{exit !(v >= t)}' || fail "exact dyadic plan clearance below threshold: $exact_lo < $exact_thr"
awk -v v="$exact_wit" -v t="$exact_thr" 'BEGIN{exit !(v < t)}' || fail "exact dyadic nominal-only witness not below threshold: $exact_wit"
echo "PASS certified avoidance: plan ix=$plan_ix iy=$plan_iy iz=$plan_iz dv=($dvx,$dvy,$dvz) m/s norm=$dvn m/s nominal_min=$plan_nom m certified_min=$min_clr m >= $thresh m; B&B boxes=$boxes pruned=$pruned leaves=$leaves; nominal-only ix=$nom_ix iy=$nom_iy iz=$nom_iz nominal=$nom_clear m rejected with witness upper=$wit_ub m < $thresh m at tick=$wit_tick (verifier boxes=$nom_boxes); exact dyadic cross-check plan_sq_lo=$exact_lo >= $exact_thr and nominal_only_witness_sq_hi=$exact_wit < $exact_thr"

# Fail-closed check: an impossible threshold must be rejected with nonzero exit.
set +e
"$ROOT/build/certified_avoidance" --threshold-m 9999 > "$ART/logs/certified_avoidance_unsafe_threshold.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "impossible threshold was accepted"
ulog="$ART/logs/certified_avoidance_unsafe_threshold.log"
assert_line "$ulog" "certified_avoidance_plan_found 0"
assert_line "$ulog" "certified_avoidance_result rejected"
echo "PASS fail-closed threshold: impossible 9999 m threshold rejected (rc=$rc)"

# Fail-closed check: an invalid burn box must be rejected with nonzero exit.
set +e
"$ROOT/build/certified_avoidance" --invalid-burn-box > "$ART/logs/certified_avoidance_invalid_box.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "invalid burn box was accepted"
ilog="$ART/logs/certified_avoidance_invalid_box.log"
assert_line "$ilog" "certified_avoidance_burn_box_valid 0"
assert_line "$ilog" "certified_avoidance_plan_found 0"
assert_line "$ilog" "certified_avoidance_result rejected"
echo "PASS fail-closed burn box: invalid box rejected (rc=$rc)"

echo "== prove_certified_avoidance PASS =="
