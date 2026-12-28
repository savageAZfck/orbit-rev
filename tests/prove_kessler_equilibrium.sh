#!/usr/bin/env bash
source "$(dirname "$0")/lib.sh"
echo "== prove_kessler_equilibrium =="
if [ ! -x "$ROOT/build/kessler_equilibrium" ] || [ "$ROOT/tools/kessler_equilibrium.rs" -nt "$ROOT/build/kessler_equilibrium" ]; then
  rustc -O --edition 2021 "$ROOT/tools/kessler_equilibrium.rs" -o "$ROOT/build/kessler_equilibrium" || fail "kessler_equilibrium build failed"
fi
"$ROOT/build/kessler_equilibrium" > "$ART/logs/kessler_equilibrium.log" 2>&1 || fail "kessler_equilibrium failed"
log="$ART/logs/kessler_equilibrium.log"
assert_line "$log" "kessler_model validated_master8_nonlinear_quadratic_fragmentation_calibrated_per_shell_cross_sections"
assert_line "$log" "kessler_nonlinear_model quadratic_shell_fragmentation_monotone_interval_endpoint"
assert_line "$log" "kessler_nonlinear_collision_terms quadratic_population_n_squared"
assert_line "$log" "kessler_nonlinear_yield_interval 1993 3000"
assert_line "$log" "kessler_nonlinear_growth_certified 1"
assert_line "$log" "kessler_linear_model tangent_jacobian_of_nonlinear_shell_map_at_initial_population"
assert_line "$log" "kessler_linear_model_scope true_tangent_jacobian_at_n0"
assert_line "$log" "kessler_master8_points 72"
assert_line "$log" "kessler_catalog_objects 14577"
assert_line "$log" "kessler_shells 72"
assert_line "$log" "kessler_shell_step_km 25.0"
assert_line "$log" "kessler_density_uncertainty_pct 2"
assert_line "$log" "kessler_velocity_uncertainty_pct 1"
assert_line "$log" "kessler_size_gcat_source data/catalog/gcat_sizes.csv"
assert_line "$log" "kessler_size_sem_source data/catalog/nasa_sem_mie.csv"
assert_line "$log" "kessler_size_rcs_source data/catalog/satcat_rcs.csv"
assert_line "$log" "kessler_size_scope gcat_projected_area_equivalent_diameter_per_dimension_flags_plus_nasa_sem_rcs_per_shell"
assert_line "$log" "kessler_gcat_rows 14577"
assert_line "$log" "kessler_gcat_payloads 11896"
assert_line "$log" "kessler_gcat_known 306"
assert_line "$log" "kessler_gcat_guessed 11590"
assert_line "$log" "kessler_sem_debris_rcs 2608"
assert_line "$log" "kessler_sem_debris_missing 73"
assert_line "$log" "kessler_sem_debris_missing_shell_local 73"
assert_line "$log" "kessler_sem_debris_missing_global 0"
assert_line "$log" "kessler_sem_points 23"
assert_line "$log" "kessler_gcat_invalid_rejected 7"
assert_line "$log" "kessler_sem_invalid_rejected 6"
assert_line "$log" "kessler_yield_interval 1993 3000"
assert_line "$log" "kessler_yield_lower_source observed_max_tracked_breakup_survivors"
assert_line "$log" "kessler_yield_upper_source declared_cap_3000"
assert_line "$log" "kessler_declared_yield_interval 1000 3000"
assert_line "$log" "kessler_coupling_same 0.70"
assert_line "$log" "kessler_coupling_adjacent 0.15"
assert_line "$log" "kessler_collatz_positive_vector 1"
assert_line "$log" "kessler_exact_dyadic_backend 1"
assert_line "$log" "kessler_exact_collatz_crosscheck 1"
assert_line "$log" "kessler_rho_lower_method max_exact_dyadic_collatz_principal_block_4x4"
assert_line "$log" "kessler_collapse_power_method fixed_endpoint_monotone_powers"
assert_line "$log" "kessler_collapse_bracket_tightened_or_equal 1"
assert_line "$log" "kessler_breakup_evidence fengyun_1c 1993 data/debris_catalog/tle_fengyun-1c-debris.txt"
assert_line "$log" "kessler_observed_max_tracked_fragments 1993"
assert_line "$log" "kessler_calibrated_yield_interval 1993 3000"
assert_line "$log" "kessler_calibrated_scenario_scope main_calibrated_data_model_observed_lower_bound_declared_upper_bound"
assert_line "$log" "kessler_growth_certified 1"
assert_line "$log" "kessler_decay_certified 0"
assert_line "$log" "kessler_decay_scenario_decay_certified 1"
assert_line "$log" "kessler_perturbed_decision undecided"
assert_line "$log" "kessler_perturbed_straddle_rejected 1"
assert_line "$log" "kessler_legacy_envelope_scope declared_uniform_hbd_0.10_0.40_m_yield_1000_3000_sensitivity"
assert_line "$log" "kessler_result ok"

val() { awk -v k="$1" '$1 == k {print $2; exit}' "$log"; }
rho_lo="$(val kessler_rho_lo)"
rho_hi="$(val kessler_rho_hi)"
[ -n "$rho_lo" ] && [ -n "$rho_hi" ] || fail "missing rho bounds"
awk -v lo="$rho_lo" -v hi="$rho_hi" 'BEGIN{exit !(lo > 1.0 && lo <= hi && hi < 25.0)}' \
  || fail "rho bracket invalid or not growth: [$rho_lo, $rho_hi]"
cy_lo="$(val kessler_collapse_year_lo)"
cy_hi="$(val kessler_collapse_year_hi)"
[ -n "$cy_lo" ] && [ -n "$cy_hi" ] || fail "missing collapse-year bounds"
awk -v lo="$cy_lo" -v hi="$cy_hi" 'BEGIN{exit !(lo >= 0 && hi > 0 && lo <= hi && hi <= 5)}' \
  || fail "collapse-year bracket invalid: [$cy_lo, $cy_hi]"
ian_lo="$(val kessler_collapse_interval_iteration_lo)"
ian_hi="$(val kessler_collapse_interval_iteration_hi)"
awk -v flo="$cy_lo" -v fhi="$cy_hi" -v ilo="$ian_lo" -v ihi="$ian_hi" 'BEGIN{exit !(flo >= ilo && fhi <= ihi)}' \
  || fail "fixed-power collapse bracket not tighter: fixed=[$cy_lo,$cy_hi] interval=[$ian_lo,$ian_hi]"
cal_lo="$(val kessler_calibrated_rho_lo)"
cal_hi="$(val kessler_calibrated_rho_hi)"
awk -v lo="$cal_lo" -v hi="$cal_hi" -v rlo="$rho_lo" -v rhi="$rho_hi" 'BEGIN{exit !(lo > 1.0 && lo <= hi && hi <= rhi && lo >= rlo)}' \
  || fail "calibrated rho bracket invalid or not tighter: [$cal_lo, $cal_hi]"
cal_cy_lo="$(val kessler_calibrated_collapse_year_lo)"
cal_cy_hi="$(val kessler_calibrated_collapse_year_hi)"
awk -v flo="$cal_cy_lo" -v fhi="$cal_cy_hi" -v mlo="$cy_lo" -v mhi="$cy_hi" 'BEGIN{exit !(flo >= mlo && fhi <= mhi && flo <= fhi)}' \
  || fail "calibrated collapse bracket invalid or not tighter: [$cal_cy_lo, $cal_cy_hi]"
nl_cy_lo="$(val kessler_nonlinear_collapse_year_lo)"
nl_cy_hi="$(val kessler_nonlinear_collapse_year_hi)"
[ -n "$nl_cy_lo" ] && [ -n "$nl_cy_hi" ] || fail "missing nonlinear collapse-year bounds"
awk -v lo="$nl_cy_lo" -v hi="$nl_cy_hi" -v mlo="$cy_lo" -v mhi="$cy_hi" 'BEGIN{exit !(lo >= 1 && lo <= hi && hi <= mhi && lo >= mlo && hi <= 5)}' \
  || fail "nonlinear collapse bracket invalid or outside linear sensitivity bracket: nonlinear=[$nl_cy_lo,$nl_cy_hi] linear=[$cy_lo,$cy_hi]"
nl_line="$(awk '$1 == "kessler_nonlinear_population_year" && $2 == 1 {print $3, $4; exit}' "$log")"
[ -n "$nl_line" ] || fail "missing nonlinear population checkpoint year 1"
nl_plo="$(echo "$nl_line" | awk '{print $1}')"
nl_phi="$(echo "$nl_line" | awk '{print $2}')"
awk -v lo="$nl_plo" -v hi="$nl_phi" 'BEGIN{exit !(lo > 0 && lo <= hi)}' \
  || fail "invalid nonlinear population checkpoint year 1: [$nl_plo, $nl_phi]"
[ "$(grep -c '^kessler_population_year ' "$log")" = 8 ] || fail "expected 8 multi-year population checkpoints"
for y in 1 2 3 5 10 20 50 100; do
  line="$(awk -v y="$y" '$1 == "kessler_population_year" && $2 == y {print $3, $4; exit}' "$log")"
  [ -n "$line" ] || fail "missing population checkpoint year $y"
  plo="$(echo "$line" | awk '{print $1}')"
  phi="$(echo "$line" | awk '{print $2}')"
  awk -v lo="$plo" -v hi="$phi" 'BEGIN{exit !(lo > 0 && lo <= hi)}' \
    || fail "invalid population checkpoint at year $y: [$plo, $phi]"
done
pop_lo="$(val kessler_initial_population_lo)"
pop_hi="$(val kessler_initial_population_hi)"
awk -v lo="$pop_lo" -v hi="$pop_hi" 'BEGIN{exit !(lo > 0 && lo <= hi)}' \
  || fail "initial population envelope invalid: [$pop_lo, $pop_hi]"
d_lo="$(val kessler_decay_scenario_rho_lo)"
d_hi="$(val kessler_decay_scenario_rho_hi)"
awk -v lo="$d_lo" -v hi="$d_hi" 'BEGIN{exit !(lo <= hi && hi < 1.0)}' \
  || fail "decay scenario not certified: [$d_lo, $d_hi]"
q_lo="$(val kessler_perturbed_rho_lo)"
q_hi="$(val kessler_perturbed_rho_hi)"
awk -v lo="$q_lo" -v hi="$q_hi" 'BEGIN{exit !(lo < 1.0 && hi > 1.0 && lo <= hi)}' \
  || fail "perturbed scenario did not straddle 1: [$q_lo, $q_hi]"
sig_lo="$(awk '/^kessler_sigma_m2_min_max /{print $2}' "$log")"
sig_hi="$(awk '/^kessler_sigma_m2_min_max /{print $3}' "$log")"
awk -v lo="$sig_lo" -v hi="$sig_hi" 'BEGIN{exit !(lo > 0 && lo <= hi)}' \
  || fail "calibrated per-shell cross-section range invalid: [$sig_lo, $sig_hi]"
# The data-calibrated main model must give a far tighter collapse bracket than
# the legacy declared uniform-HBD sensitivity envelope.
env_rho_lo="$(val kessler_legacy_envelope_rho_lo)"
env_rho_hi="$(val kessler_legacy_envelope_rho_hi)"
env_cy_lo="$(val kessler_legacy_envelope_collapse_year_lo)"
env_cy_hi="$(val kessler_legacy_envelope_collapse_year_hi)"
awk -v lo="$env_rho_lo" -v hi="$env_rho_hi" 'BEGIN{exit !(lo > 0 && lo <= hi)}' \
  || fail "legacy envelope rho invalid: [$env_rho_lo, $env_rho_hi]"
awk -v mlo="$cy_lo" -v mhi="$cy_hi" -v elo="$env_cy_lo" -v ehi="$env_cy_hi" \
  'BEGIN{exit !(mlo <= mhi && mhi < elo && elo <= ehi)}' \
  || fail "main calibrated collapse bracket not strictly tighter than legacy envelope: main=[$cy_lo,$cy_hi] legacy=[$env_cy_lo,$env_cy_hi]"
# Real object-size (CelesTrak SATCAT RCS) evidence receipts.
val_str() { awk -v k="$1" '$1 == k {print $2; exit}' "$log"; }
assert_line "$log" "kessler_rcs_source data/catalog/satcat_rcs.csv"
[ "$(val_str kessler_rcs_catalog_rows)" = 14577 ] || fail "RCS CSV catalog rows != 14577"
[ "$(val_str kessler_rcs_matched_objects)" = 14577 ] || fail "RCS matched objects != 14577"
[ "$(val_str kessler_rcs_coverage_objects)" = 2968 ] || fail "RCS coverage objects != 2968"
[ "$(val_str kessler_rcs_debris_total)" = 2681 ] || fail "RCS debris total != 2681"
[ "$(val_str kessler_rcs_debris_with_rcs)" = 2608 ] || fail "RCS debris with RCS != 2608"
[ "$(val_str kessler_rcs_payload_total)" = 11896 ] || fail "RCS payload total != 11896"
[ "$(val_str kessler_rcs_payload_with_rcs)" = 360 ] || fail "RCS payload with RCS != 360"
assert_line "$log" "kessler_rcs_scenario_scope rcs_equivalent_area_diameter_debris_pair_half_iqr_global_sensitivity"
rcs_inv="$(val_str kessler_rcs_invalid_rejected)"
[ "$rcs_inv" = 6 ] || fail "RCS invalid fixture rejection count != 6: $rcs_inv"
hbd_lo="$(awk '/^kessler_rcs_hbd_scenario_m /{print $2}' "$log")"
hbd_hi="$(awk '/^kessler_rcs_hbd_scenario_m /{print $3}' "$log")"
awk -v lo="$hbd_lo" -v hi="$hbd_hi" 'BEGIN{exit !(lo > 0.10 && hi > lo && hi < 0.40)}' \
  || fail "RCS HBD sensitivity bracket not inside (0.10,0.40) envelope: [$hbd_lo, $hbd_hi]"
rsig_lo="$(awk '/^kessler_rcs_sigma_scenario_m2 /{print $2}' "$log")"
rsig_hi="$(awk '/^kessler_rcs_sigma_scenario_m2 /{print $3}' "$log")"
awk -v lo="$rsig_lo" -v hi="$rsig_hi" 'BEGIN{exit !(lo > 0 && lo <= hi)}' \
  || fail "RCS sensitivity sigma invalid: [$rsig_lo, $rsig_hi]"
rcs_lo="$(val_str kessler_rcs_scenario_rho_lo)"
rcs_hi="$(val_str kessler_rcs_scenario_rho_hi)"
awk -v lo="$rcs_lo" -v hi="$rcs_hi" 'BEGIN{exit !(lo > 1.0 && lo <= hi && hi < 2.0)}' \
  || fail "RCS global-debris sensitivity rho invalid: [$rcs_lo, $rcs_hi]"
rcs_cy_lo="$(val_str kessler_rcs_scenario_collapse_year_lo)"
rcs_cy_hi="$(val_str kessler_rcs_scenario_collapse_year_hi)"
awk -v flo="$rcs_cy_lo" -v fhi="$rcs_cy_hi" 'BEGIN{exit !(flo >= 1 && flo <= fhi)}' \
  || fail "RCS sensitivity collapse bracket invalid: [$rcs_cy_lo, $rcs_cy_hi]"
# Calibrated payload and debris equivalent-diameter receipts.
plc_med="$(val_str kessler_gcat_payload_d_eq_median_m)"
awk -v v="$plc_med" 'BEGIN{exit !(v > 1.0 && v < 30.0)}' \
  || fail "payload equivalent-diameter median invalid: $plc_med"
deb_lc="$(awk '/^kessler_sem_debris_d_eq_m /{print $2, $3, $4, $5, $6}' "$log")"
set -- $deb_lc
[ "$#" = 5 ] || fail "missing SEM debris equivalent-diameter quantiles"
awk -v a="$1" -v b="$2" -v c="$3" -v d="$4" -v e="$5" \
  'BEGIN{exit !(a>0 && a<=b && b<=c && c<=d && d<=e && e<2.0)}' \
  || fail "SEM debris equivalent-diameter quantiles invalid: $deb_lc"
echo "PASS validated Kessler equilibrium: 14,577 real catalog objects, 72 MASTER-8 shells, projected-area GCAT payload equivalent diameters (11,896) and NASA-SEM debris RCS equivalent diameters (2,608/2,681; 73 missing bounded shell-locally), nonlinear quadratic fragmentation collapse years in [$nl_cy_lo,$nl_cy_hi] (monotone interval endpoint), tangent-Jacobian linear sensitivity rho=[$rho_lo,$rho_hi] (growth certified, exact-dyadic cross-checked), linear collapse years in [$cy_lo,$cy_hi] (fixed-endpoint powers; legacy declared-HBD envelope sensitivity collapse [$env_cy_lo,$env_cy_hi]), RCS global-debris sensitivity collapse [$rcs_cy_lo,$rcs_cy_hi], 8 multi-year population checkpoints, decay sanity rho_hi=$d_hi, perturbed straddle [$q_lo,$q_hi] rejected"
echo "== prove_kessler_equilibrium PASS =="
