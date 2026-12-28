#!/usr/bin/env bash
# gen_doc_receipts.sh - build numbered receipt blocks from proof logs.
#
# The generated blocks live in README.md and NASA_EVALUATION.md between
#   <!-- RECEIPTS:BEGIN <name> -->
#   <!-- RECEIPTS:END <name> -->
# markers.  Every value in a block is read from artifacts/logs/*.log or
# artifacts/ane/*.log, so a numeric or timing claim in the docs cannot drift
# from the proof receipts.  No Python, no external libraries.
#
# Usage:
#   bash tests/gen_doc_receipts.sh            # inject or refresh blocks
#   bash tests/gen_doc_receipts.sh --check    # fail if a block is missing/stale
#   bash tests/gen_doc_receipts.sh --print    # print generated blocks only
#   bash tests/gen_doc_receipts.sh --root DIR # use DIR instead of repo root
#
# Set RECEIPTS_ROOT to override the root directory.
set -euo pipefail

SELF_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ROOT="${RECEIPTS_ROOT:-$SELF_ROOT}"
MODE="write"

usage() {
  sed -n '2,18p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
}

while [ $# -gt 0 ]; do
  case "$1" in
    --check) MODE="check" ;;
    --print) MODE="print" ;;
    --root) [ $# -ge 2 ] || { echo "missing value for --root" >&2; exit 2; }; ROOT="$2"; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "unknown argument: $1 (try --help)" >&2; exit 2 ;;
  esac
  shift
done

BLOCKS="README_RECEIPTS NASA_RESULTS"

block_header() {
  case "$1" in
    README_RECEIPTS)
      printf '| Receipt | Value | Source |\n'
      printf '| --- | ---: | --- |\n'
      ;;
    NASA_RESULTS)
      printf '| Check | Result | Source |\n'
      printf '| --- | ---: | --- |\n'
      ;;
    *) echo "internal error: unknown block $1" >&2; exit 2 ;;
  esac
}

block_doc() {
  case "$1" in
    README_RECEIPTS) echo "README.md" ;;
    NASA_RESULTS) echo "NASA_EVALUATION.md" ;;
  esac
}

marker_begin() { printf '<!-- RECEIPTS:BEGIN %s -->' "$1"; }
marker_end() { printf '<!-- RECEIPTS:END %s -->' "$1"; }

# Receipt specification: block|label|source (under artifacts/)|key
# key may be "key1+key2" to join values with " / " (for interval bounds).
# The value is the rest of the log line after the key, so inline sub-fields
# (for example "key sub 1.0") are kept verbatim.
read -r -d '' SPEC <<'SPEC' || true
# --- README.md receipt block ---
README_RECEIPTS|Certified FE model|certified_fe.log|certified_fe_model
README_RECEIPTS|Certified FE synthetic Pc lower / upper ppm|certified_fe.log|certified_fe_synthetic_ppm_lo+certified_fe_synthetic_ppm_hi
README_RECEIPTS|Certified FE NASA/CARA encounter-plane Pc lower / upper ppm|certified_fe.log|certified_fe_nasa_ppm_lo+certified_fe_nasa_ppm_hi
README_RECEIPTS|Certified FE synthetic width ppm|certified_fe.log|certified_fe_width_ppm
README_RECEIPTS|Certified OD model|certified_od.log|certified_od_model
README_RECEIPTS|Certified OD measurement scope|certified_od.log|certified_od_measurement
README_RECEIPTS|Certified OD contraction factor|certified_od.log|certified_od_contraction_factor
README_RECEIPTS|Certified OD box radius position km|certified_od.log|certified_od_box_radius_pos_km
README_RECEIPTS|Certified OD box radius velocity km/s|certified_od.log|certified_od_box_radius_vel_km_s
README_RECEIPTS|Certified OD model error applied|certified_od.log|certified_od_model_error_applied
README_RECEIPTS|Certified OD exact backend|certified_od.log|certified_od_exact_backend
README_RECEIPTS|Certified OD exact h contained in f64 box|certified_od.log|certified_od_exact_h_contained_in_f64
README_RECEIPTS|Certified OD station coords exact|certified_od.log|certified_od_station_coords_exact
README_RECEIPTS|Certified OD station source decimal strings|certified_od.log|certified_od_station_source_decimal_strings
README_RECEIPTS|Certified OD station containment negative|certified_od.log|certified_od_station_containment_negative
README_RECEIPTS|Certified OD exact contraction upper|certified_od.log|certified_od_exact_contraction_upper
README_RECEIPTS|Certified OD exact Krawczyk inclusion|certified_od.log|certified_od_exact_krawczyk_inclusion
README_RECEIPTS|Certified OD exact left-inverse residual upper|certified_od.log|certified_od_exact_left_inverse_residual_upper
README_RECEIPTS|Certified OD out-of-sigma rejected|certified_od.log|certified_od_out_of_sigma_rejected
README_RECEIPTS|Recorded SLR OD data SHA-256|recorded_od.log|recorded_od_data_sha256
README_RECEIPTS|Recorded SLR OD station coords exact|recorded_od.log|recorded_od_station_coords_exact
README_RECEIPTS|Recorded SLR OD station source decimal strings|recorded_od.log|recorded_od_station_source_decimal_strings
README_RECEIPTS|Recorded SLR OD station containment negative|recorded_od.log|recorded_od_station_containment_negative
README_RECEIPTS|Recorded SLR OD observations|recorded_od.log|recorded_od_observations
README_RECEIPTS|Recorded SLR OD fit RMS km|recorded_od.log|recorded_od_fit_rms_km
README_RECEIPTS|Recorded SLR OD fit max abs km|recorded_od.log|recorded_od_fit_max_abs_km
README_RECEIPTS|Recorded SLR OD Krawczyk contraction|recorded_od.log|recorded_od_krawczyk_contraction
README_RECEIPTS|Recorded SLR OD Krawczyk inclusion|recorded_od.log|recorded_od_krawczyk_inclusion
README_RECEIPTS|Recorded SLR OD scope|recorded_od.log|recorded_od_scope
README_RECEIPTS|Recorded radar data SHA-256|recorded_radar.log|recorded_radar_data_sha256
README_RECEIPTS|Recorded radar source talk / paper SHA-256|recorded_radar.log|recorded_radar_source_talk_sha256+recorded_radar_source_paper_sha256
README_RECEIPTS|Recorded radar satellite / NORAD / station|recorded_radar.log|recorded_radar_catalog_satellite+recorded_radar_norad+recorded_radar_station
README_RECEIPTS|Recorded radar observations / observables|recorded_radar.log|recorded_radar_observations_count+recorded_radar_observables_count
README_RECEIPTS|Recorded radar fit RMS range m|recorded_radar.log|recorded_radar_fit_rms_range_m
README_RECEIPTS|Recorded radar fit max range m|recorded_radar.log|recorded_radar_fit_max_range_m
README_RECEIPTS|Recorded radar fit RMS range-rate m/s|recorded_radar.log|recorded_radar_fit_rms_range_rate_m_s
README_RECEIPTS|Recorded radar obs within declared box|recorded_radar.log|recorded_radar_obs_within_sigma_box
README_RECEIPTS|Recorded radar scope|recorded_radar.log|recorded_radar_scope
README_RECEIPTS|Recorded radar Krawczyk inclusion|recorded_radar.log|recorded_radar_interval_krawczyk_inclusion
README_RECEIPTS|Recorded radar Krawczyk contraction|recorded_radar.log|recorded_radar_interval_krawczyk_contraction
README_RECEIPTS|Recorded radar Krawczyk observable mode|recorded_radar.log|recorded_radar_krawczyk_observable_mode
README_RECEIPTS|Recorded radar Krawczyk scope|recorded_radar.log|recorded_radar_interval_scope
README_RECEIPTS|Recorded SLR multi-orbit satellite / observations|recorded_slr_full.log|recorded_slr_full_catalog_satellite+recorded_slr_full_observations
README_RECEIPTS|Recorded SLR multi-orbit stations / pass segments / arc hours|recorded_slr_full.log|recorded_slr_full_station_count+recorded_slr_full_pass_segments+recorded_slr_full_arc_hours
README_RECEIPTS|Recorded SLR multi-orbit fit RMS / max km|recorded_slr_full.log|recorded_slr_full_fit_rms_km+recorded_slr_full_fit_max_abs_km
README_RECEIPTS|Recorded SLR multi-orbit shooting segments / unknowns / equations|recorded_slr_full.log|recorded_slr_full_multiple_shooting_segments+recorded_slr_full_multiple_shooting_unknowns+recorded_slr_full_multiple_shooting_equations
README_RECEIPTS|Recorded SLR multi-orbit max shooting segment s|recorded_slr_full.log|recorded_slr_full_multiple_shooting_max_segment_s
README_RECEIPTS|Recorded SLR multi-orbit Krawczyk projected normal equations|recorded_slr_full.log|recorded_slr_full_krawczyk_projected_normal_equations
README_RECEIPTS|Recorded SLR multi-orbit Krawczyk contraction|recorded_slr_full.log|recorded_slr_full_interval_krawczyk_contraction
README_RECEIPTS|Recorded SLR multi-orbit Krawczyk full arc|recorded_slr_full.log|recorded_slr_full_interval_krawczyk_full_arc
README_RECEIPTS|Recorded SLR multi-orbit Krawczyk center / max scaled|recorded_slr_full.log|recorded_slr_full_krawczyk_center_max_scaled+recorded_slr_full_krawczyk_max_abs_scaled
README_RECEIPTS|Recorded SLR multi-orbit scope|recorded_slr_full.log|recorded_slr_full_scope
README_RECEIPTS|Certified OD tampered observations disjoint|certified_od.log|certified_od_tampered_disjoint
README_RECEIPTS|Certified FMM model|certified_fmm.log|certified_fmm_model
README_RECEIPTS|Certified FMM rigorous error upper|certified_fmm.log|certified_fmm_rigorous_error_upper
README_RECEIPTS|Certified FMM direct sample error upper|certified_fmm.log|certified_fmm_direct_sample_error_upper
README_RECEIPTS|Certified FMM exact dyadic backend|certified_fmm.log|certified_fmm_exact_dyadic_backend
README_RECEIPTS|Certified FMM exact dyadic targets|certified_fmm.log|certified_fmm_exact_dyadic_targets
README_RECEIPTS|Certified FMM exact all targets|certified_fmm.log|certified_fmm_exact_all_targets
README_RECEIPTS|Certified FMM exact targets moderate / 50k|certified_fmm.log|certified_fmm_exact_moderate_targets+certified_fmm_exact_50k_targets
README_RECEIPTS|Certified FMM tight bound rejected|certified_fmm.log|certified_fmm_tight_bound_rejected
README_RECEIPTS|Kessler model|kessler_equilibrium.log|kessler_model
README_RECEIPTS|Kessler nonlinear model|kessler_equilibrium.log|kessler_nonlinear_model
README_RECEIPTS|Kessler nonlinear collision terms|kessler_equilibrium.log|kessler_nonlinear_collision_terms
README_RECEIPTS|Kessler nonlinear collapse year lower / upper|kessler_equilibrium.log|kessler_nonlinear_collapse_year_lo+kessler_nonlinear_collapse_year_hi
README_RECEIPTS|Kessler nonlinear growth certified|kessler_equilibrium.log|kessler_nonlinear_growth_certified
README_RECEIPTS|Kessler linear model|kessler_equilibrium.log|kessler_linear_model
README_RECEIPTS|Kessler linear model scope|kessler_equilibrium.log|kessler_linear_model_scope
README_RECEIPTS|Kessler spectral radius lower / upper|kessler_equilibrium.log|kessler_rho_lo+kessler_rho_hi
README_RECEIPTS|Kessler growth certified|kessler_equilibrium.log|kessler_growth_certified
README_RECEIPTS|Kessler collapse year lower / upper|kessler_equilibrium.log|kessler_collapse_year_lo+kessler_collapse_year_hi
README_RECEIPTS|Kessler calibrated yield interval|kessler_equilibrium.log|kessler_calibrated_yield_interval
README_RECEIPTS|Kessler calibrated spectral radius lower / upper|kessler_equilibrium.log|kessler_calibrated_rho_lo+kessler_calibrated_rho_hi
README_RECEIPTS|Kessler calibrated collapse year lower / upper|kessler_equilibrium.log|kessler_calibrated_collapse_year_lo+kessler_calibrated_collapse_year_hi
README_RECEIPTS|Kessler interval-power collapse year lower / upper|kessler_equilibrium.log|kessler_collapse_interval_iteration_lo+kessler_collapse_interval_iteration_hi
README_RECEIPTS|Kessler exact dyadic backend|kessler_equilibrium.log|kessler_exact_dyadic_backend
README_RECEIPTS|Kessler exact Collatz cross-check|kessler_equilibrium.log|kessler_exact_collatz_crosscheck
README_RECEIPTS|Kessler size model scope|kessler_equilibrium.log|kessler_size_scope
README_RECEIPTS|Kessler GCAT payload median equivalent diameter m|kessler_equilibrium.log|kessler_gcat_payload_d_eq_median_m
README_RECEIPTS|Kessler NASA SEM debris equivalent-diameter quantiles m|kessler_equilibrium.log|kessler_sem_debris_d_eq_m
README_RECEIPTS|Kessler missing-RCS debris shell-local / global|kessler_equilibrium.log|kessler_sem_debris_missing_shell_local+kessler_sem_debris_missing_global
README_RECEIPTS|Kessler per-shell collision cross-section min / max m2|kessler_equilibrium.log|kessler_sigma_m2_min_max
README_RECEIPTS|Kessler calibrated yield interval|kessler_equilibrium.log|kessler_yield_interval
README_RECEIPTS|Kessler yield lower source|kessler_equilibrium.log|kessler_yield_lower_source
README_RECEIPTS|Kessler yield upper source|kessler_equilibrium.log|kessler_yield_upper_source
README_RECEIPTS|Kessler legacy declared-envelope rho lower / upper|kessler_equilibrium.log|kessler_legacy_envelope_rho_lo+kessler_legacy_envelope_rho_hi
README_RECEIPTS|Kessler legacy declared-envelope collapse year lower / upper|kessler_equilibrium.log|kessler_legacy_envelope_collapse_year_lo+kessler_legacy_envelope_collapse_year_hi
README_RECEIPTS|Kessler GCAT invalid fixtures rejected|kessler_equilibrium.log|kessler_gcat_invalid_rejected
README_RECEIPTS|Kessler SEM invalid fixtures rejected|kessler_equilibrium.log|kessler_sem_invalid_rejected
README_RECEIPTS|Kessler RCS coverage objects|kessler_equilibrium.log|kessler_rcs_coverage_objects
README_RECEIPTS|Kessler RCS debris d_eq quantiles m|kessler_equilibrium.log|kessler_rcs_debris_d_eq_m
README_RECEIPTS|Kessler RCS HBD scenario m|kessler_equilibrium.log|kessler_rcs_hbd_scenario_m
README_RECEIPTS|Kessler RCS scenario rho lower / upper|kessler_equilibrium.log|kessler_rcs_scenario_rho_lo+kessler_rcs_scenario_rho_hi
README_RECEIPTS|Kessler RCS scenario collapse year lower / upper|kessler_equilibrium.log|kessler_rcs_scenario_collapse_year_lo+kessler_rcs_scenario_collapse_year_hi
README_RECEIPTS|Kessler RCS scenario scope|kessler_equilibrium.log|kessler_rcs_scenario_scope
README_RECEIPTS|Kessler perturbed straddle rejected|kessler_equilibrium.log|kessler_perturbed_straddle_rejected
README_RECEIPTS|Certified avoidance model|certified_avoidance.log|certified_avoidance_model
README_RECEIPTS|Certified avoidance dynamics|certified_avoidance.log|certified_avoidance_dynamics
README_RECEIPTS|Certified avoidance J2 term|certified_avoidance.log|certified_avoidance_j2_term
README_RECEIPTS|Certified avoidance out-of-plane state|certified_avoidance.log|certified_avoidance_out_of_plane_state
README_RECEIPTS|Certified avoidance plan dv norm m/s|certified_avoidance.log|certified_avoidance_plan_dv_norm_m_s
README_RECEIPTS|Certified avoidance minimum clearance m|certified_avoidance.log|certified_avoidance_min_clearance_m
README_RECEIPTS|Certified avoidance uncertainty box certified|certified_avoidance.log|certified_avoidance_uncertainty_box_certified
README_RECEIPTS|Certified avoidance nominal-only rejected|certified_avoidance.log|certified_avoidance_nominal_only_rejected
README_RECEIPTS|Certified avoidance exact backend|certified_avoidance.log|certified_avoidance_exact_backend
README_RECEIPTS|Certified avoidance exact dyadic cross-check|certified_avoidance.log|certified_avoidance_exact_dyadic_crosscheck
README_RECEIPTS|Certified P_c screen model|certified_pc_screen.log|pc_screen_model
README_RECEIPTS|Certified P_c screen method|certified_pc_screen.log|pc_screen_method
README_RECEIPTS|Certified P_c screen scope|certified_pc_screen.log|pc_screen_scope
README_RECEIPTS|Certified P_c screen catalog objects|certified_pc_screen.log|pc_screen_catalog_objects
README_RECEIPTS|Certified P_c screen close pairs|certified_pc_screen.log|pc_screen_pairs
README_RECEIPTS|Certified P_c screen total P_c lower / upper ppm|certified_pc_screen.log|pc_screen_total_pc_ppm_lo+pc_screen_total_pc_ppm_hi
README_RECEIPTS|Certified P_c screen top-k|certified_pc_screen.log|pc_screen_topk
README_RECEIPTS|Certified P_c screen top-k separated|certified_pc_screen.log|pc_screen_topk_separated
README_RECEIPTS|Certified P_c screen invalid covariance rejected|certified_pc_screen.log|pc_screen_invalid_cov_rejected
README_RECEIPTS|Certified P_c screen NaN distance rejected|certified_pc_screen.log|pc_screen_nan_distance_rejected
README_RECEIPTS|Full-catalog objects|catalog_shards.log|catalog_objects
README_RECEIPTS|Full-catalog shards|catalog_shards.log|catalog_shards
README_RECEIPTS|Full-catalog shard records|catalog_shards.log|catalog_shard_records
README_RECEIPTS|Full-catalog reversible roundtrip max delta|catalog_shards.log|catalog_reversible_roundtrip_max_delta
README_RECEIPTS|Full-catalog threshold attestation scheme|catalog_shards.log|threshold_attestation_scheme
README_RECEIPTS|Full-catalog Byzantine tamper culprit|catalog_shards.log|byzantine_tamper_culprit
README_RECEIPTS|Full-catalog Byzantine drop shard|catalog_shards.log|byzantine_drop_shard
README_RECEIPTS|Full-catalog result|catalog_shards.log|byzantine_catalog_result
README_RECEIPTS|J2+drag fields|orbit_j2_drag_run.log|j2dr_fields
README_RECEIPTS|J2+drag burn dV|orbit_j2_drag_run.log|j2dr_burn_dv
README_RECEIPTS|J2+drag burn rewind max delta|orbit_j2_drag_run.log|j2dr_burn_rewind_max_delta
README_RECEIPTS|J2+drag long horizon ticks|orbit_j2_drag_run.log|j2dr_horizon_ticks
README_RECEIPTS|J2+drag long rewind max delta|orbit_j2_drag_run.log|j2dr_long_rewind_max_delta
README_RECEIPTS|J2+drag stored snapshots|orbit_j2_drag_run.log|j2dr_stored_snapshots
README_RECEIPTS|J2+drag result|orbit_j2_drag_run.log|j2dr_result
README_RECEIPTS|J2 gate model|orbit_j2_drag_gate_export.log|j2dr_gate_model
README_RECEIPTS|J2 gate width|orbit_j2_drag_gate_export.log|j2dr_gate_width
README_RECEIPTS|J2 gate count|orbit_j2_drag_gate_export.log|j2dr_gate_gates
README_RECEIPTS|J2 gate wires|orbit_j2_drag_gate_export.log|j2dr_gate_wires
README_RECEIPTS|J2 gate parity vectors|orbit_j2_drag_gate_export.log|j2dr_gate_vectors
README_RECEIPTS|J2 gate compiler model|orbit_j2_drag_gate_export.log|j2dr_gate_compiler_model
README_RECEIPTS|J2 gate compiler gates / wires / ancillas|orbit_j2_drag_gate_export.log|j2dr_gate_compiler_gates+j2dr_gate_compiler_wires+j2dr_gate_compiler_ancilla
README_RECEIPTS|J2 gate compiler Toffoli / CNOT / NOT|orbit_j2_drag_gate_export.log|j2dr_gate_compiler_toffoli+j2dr_gate_compiler_cnot+j2dr_gate_compiler_not
README_RECEIPTS|J2 gate compiler verified roundtrips|orbit_j2_drag_gate_export.log|j2dr_gate_compiler_roundtrips
README_RECEIPTS|J2 gate compiler adiabatic cert / verilog parity / oracle parity / result|orbit_j2_drag_gate_export.log|j2dr_gate_compiler_adiabatic_cert+j2dr_gate_compiler_verilog_sim_parity+j2dr_gate_compiler_oracle_parity+j2dr_gate_compiler_result
README_RECEIPTS|Orbit fields|orbit_run.log|orbit_fields
README_RECEIPTS|Orbit energy drift|orbit_run.log|energy_drift
README_RECEIPTS|Orbit momentum delta|orbit_run.log|momentum_delta
README_RECEIPTS|Orbit angular momentum delta|orbit_run.log|angular_momentum_delta
README_RECEIPTS|Orbit rewind max delta|orbit_run.log|rewind_max_delta
README_RECEIPTS|Debris fields|debris_run.log|debris_fields
README_RECEIPTS|Debris collision avoided|debris_run.log|collision_avoided
README_RECEIPTS|Debris stored snapshots|debris_run.log|stored_snapshots
README_RECEIPTS|Debris rewind max delta|debris_run.log|rewind_max_delta
README_RECEIPTS|Revtrain fields|rtrain_run.log|orbit_revtrain_fields
README_RECEIPTS|Revtrain unlearn max delta|rtrain_run.log|unlearn_max_delta
README_RECEIPTS|Encrypted conjunction fields|enc_conjunction_run.log|enc_conjunction_fields
README_RECEIPTS|Encrypted conjunction full Foster-Estes ppm|enc_conjunction_run.log|enc_pc_full_foster_estes_ppm
README_RECEIPTS|Encrypted conjunction wrong-key collisions|enc_conjunction_run.log|enc_pc_wrong_key_collisions
README_RECEIPTS|Mesh objects|constellation_run.log|mesh_objects
README_RECEIPTS|Mesh shards|constellation_run.log|constellation_shards
README_RECEIPTS|Mesh seam state max delta|constellation_run.log|seam_state_max_delta
README_RECEIPTS|Malicious screen result|malicious_screen.log|malicious_result
README_RECEIPTS|Hifi model|op_hifi.log|hifi_model
README_RECEIPTS|Hifi frame model|op_hifi.log|hifi_frame_model
README_RECEIPTS|Hifi NRLMSISE-00 density at 400 km|op_hifi.log|hifi_atmosphere_check
README_RECEIPTS|Orekit 24 h RMS drag off km|op_hifi.log|orekit_nodrag_pos_rms_24h_km
README_RECEIPTS|Orekit 24 h RMS simple exponential drag km|op_hifi.log|orekit_simple_exp_pos_rms_24h_km
README_RECEIPTS|Orekit 24 h RMS NRLMSISE-00 drag km|op_hifi.log|orekit_nrlmsise00_pos_rms_24h_km
README_RECEIPTS|NASA CARA recomputed full Foster-Estes P_c ppm|op_hifi.log|fe_pc_nasa_cdm_ppm
README_RECEIPTS|NASA CARA CDM parsed self-consistency P_c ppm|op_hifi.log|fe_pc_nasa_cdm_parsed_ppm
README_RECEIPTS|NASA CARA published P_c ppm|op_hifi.log|fe_pc_nasa_cdm_published_ppm
README_RECEIPTS|FMM validation relative RMS (4096)|op_fmm.log|fmm_error_rms
README_RECEIPTS|FMM 50,000-object speedup|op_fmm.log|fmm_speedup_50k_measured
README_RECEIPTS|MASTER-8 reference shell flux per m2 year|op_crash.log|reference_shell_flux_per_m2_year
README_RECEIPTS|CRASH clock years per satellite|op_crash.log|crash_clock_years_per_satellite
README_RECEIPTS|CRASH clock constellation years|op_crash.log|crash_clock_constellation_years
README_RECEIPTS|ANE orbit arm latency min / p50 / p95 / p99 / max us|ane/bench_orbit.log|latency_min_us+latency_p50_us+latency_p95_us+latency_p99_us+latency_max_us
README_RECEIPTS|ANE orbit arm target p99 us / pass|ane/bench_orbit.log|target_p99_us+latency_pass
README_RECEIPTS|ANE constellation arm latency min / p50 / p95 / p99 / max us|ane/bench_constellation.log|latency_min_us+latency_p50_us+latency_p95_us+latency_p99_us+latency_max_us
README_RECEIPTS|ANE constellation arm target p99 us / pass|ane/bench_constellation.log|target_p99_us+latency_pass
README_RECEIPTS|ANE nonlinear J2 plane model|ane_j2_plane.log|j2_plane_model
README_RECEIPTS|ANE nonlinear J2 plane execution|ane_j2_plane.log|j2_plane_execution
README_RECEIPTS|ANE nonlinear J2 plane lanes / Newton iterations|ane_j2_plane.log|j2_plane_lanes+j2_plane_newton_iterations
README_RECEIPTS|ANE nonlinear J2 plane parity / max abs err / max rel err|ane_j2_plane.log|j2_plane_parity_ok+j2_plane_max_abs_err+j2_plane_max_rel_err
# --- NASA_EVALUATION.md independent verification block ---
NASA_RESULTS|EGM96 gravity degree/order|op_hifi.log|hifi_gravity_degree_order
NASA_RESULTS|NRLMSISE-00 density at 400 km|op_hifi.log|hifi_atmosphere_check
NASA_RESULTS|Orekit 24 h RMS, drag off (8 satellites), km|op_hifi.log|orekit_nodrag_pos_rms_24h_km
NASA_RESULTS|Orekit 24 h RMS, simple exponential drag, km|op_hifi.log|orekit_simple_exp_pos_rms_24h_km
NASA_RESULTS|Orekit 24 h RMS, NRLMSISE-00 drag, km|op_hifi.log|orekit_nrlmsise00_pos_rms_24h_km
NASA_RESULTS|NASA CARA CDM recomputed full Foster-Estes P_c, ppm|op_hifi.log|fe_pc_nasa_cdm_ppm
NASA_RESULTS|NASA CARA CDM parsed self-consistency P_c, ppm|op_hifi.log|fe_pc_nasa_cdm_parsed_ppm
NASA_RESULTS|NASA CARA published P_c, ppm|op_hifi.log|fe_pc_nasa_cdm_published_ppm
NASA_RESULTS|FMM validation relative RMS (N=4096)|op_fmm.log|fmm_error_rms
NASA_RESULTS|FMM 50,000-object speedup vs measured direct|op_fmm.log|fmm_speedup_50k_measured
NASA_RESULTS|Real catalog screened|op_crash.log|catalog_objects
NASA_RESULTS|MASTER-8 reference shell flux, 800+/-50 km|op_crash.log|reference_shell_flux_per_m2_year
NASA_RESULTS|CRASH clock, 10k sats x 10 m2 at 800+/-50 km, years|op_crash.log|crash_clock_constellation_years
NASA_RESULTS|Zero-float certified FE Pc, synthetic case, ppm|certified_fe.log|certified_fe_synthetic_ppm_lo+certified_fe_synthetic_ppm_hi
NASA_RESULTS|Certified Krawczyk OD contraction (ISS, radar geometry, sigma box)|certified_od.log|certified_od_contraction_factor
NASA_RESULTS|Certified OD exact-dyadic contraction upper|certified_od.log|certified_od_exact_contraction_upper
NASA_RESULTS|Recorded SLR OD fit RMS, GRACE-FO-1, km|recorded_od.log|recorded_od_fit_rms_km
NASA_RESULTS|Recorded SLR OD Krawczyk contraction|recorded_od.log|recorded_od_krawczyk_contraction
NASA_RESULTS|Recorded radar OD fit RMS range, PROBA-1 EISCAT, m|recorded_radar.log|recorded_radar_fit_rms_range_m
NASA_RESULTS|Recorded radar OD fit RMS range-rate, m/s|recorded_radar.log|recorded_radar_fit_rms_range_rate_m_s
NASA_RESULTS|Recorded radar OD Krawczyk inclusion / contraction|recorded_radar.log|recorded_radar_interval_krawczyk_inclusion+recorded_radar_interval_krawczyk_contraction
NASA_RESULTS|Recorded SLR multi-orbit fit RMS, LAGEOS-1, km|recorded_slr_full.log|recorded_slr_full_fit_rms_km
NASA_RESULTS|Recorded SLR multi-orbit Krawczyk contraction / full arc|recorded_slr_full.log|recorded_slr_full_interval_krawczyk_contraction+recorded_slr_full_interval_krawczyk_full_arc
NASA_RESULTS|ANE nonlinear fp16 J2 plane parity / max abs err|ane_j2_plane.log|j2_plane_parity_ok+j2_plane_max_abs_err
NASA_RESULTS|Kessler nonlinear quadratic fragmentation collapse year bracket|kessler_equilibrium.log|kessler_nonlinear_collapse_year_lo+kessler_nonlinear_collapse_year_hi
NASA_RESULTS|Kessler RCS scenario collapse year bracket|kessler_equilibrium.log|kessler_rcs_scenario_collapse_year_lo+kessler_rcs_scenario_collapse_year_hi
NASA_RESULTS|Kessler calibrated data-model collapse year bracket|kessler_equilibrium.log|kessler_collapse_year_lo+kessler_collapse_year_hi
NASA_RESULTS|Kessler legacy declared-envelope collapse year bracket|kessler_equilibrium.log|kessler_legacy_envelope_collapse_year_lo+kessler_legacy_envelope_collapse_year_hi
NASA_RESULTS|Certified FMM rigorous error upper (50k sample)|certified_fmm.log|certified_fmm_rigorous_error_upper
NASA_RESULTS|Kessler spectral radius bracket (growth certified)|kessler_equilibrium.log|kessler_rho_lo+kessler_rho_hi
NASA_RESULTS|Kessler collapse-year bracket (10x threshold)|kessler_equilibrium.log|kessler_collapse_year_lo+kessler_collapse_year_hi
NASA_RESULTS|Certified avoidance clearance plan (box-certified), m|certified_avoidance.log|certified_avoidance_min_clearance_m
NASA_RESULTS|Full-catalog reversible shards / objects / attestation|catalog_shards.log|catalog_shards+catalog_objects+threshold_attestation_scheme
SPEC

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
: > "$TMP/errors"

for b in $BLOCKS; do
  block_header "$b" > "$TMP/$b.body"
done

while IFS='|' read -r block label source keyspec; do
  case "$block" in ''|\#*) continue ;; esac
  case " $BLOCKS " in
    *" $block "*) ;;
    *) echo "internal error: unknown block '$block'" >&2; exit 2 ;;
  esac
  case "$source" in
    */*) rel="artifacts/$source" ;;
    *) rel="artifacts/logs/$source" ;;
  esac
  src="$ROOT/$rel"
  if [ ! -f "$src" ]; then
    printf 'MISSING file %s (block %s row: %s) -- run the proof target that writes it\n' \
      "$rel" "$block" "$label" >> "$TMP/errors"
    continue
  fi
  out=""
  ok=1
  oldIFS="$IFS"
  IFS='+'
  for key in $keyspec; do
    v="$(awk -v k="$key" '
      length($0) >= length(k) + 2 && substr($0, 1, length(k)) == k && substr($0, length(k) + 1, 1) == " " {
        v = substr($0, length(k) + 2)
        sub(/\r$/, "", v)
        sub(/[ \t]+$/, "", v)
        print v
        exit
      }
    ' "$src")"
    if [ -z "$v" ]; then
      printf 'MISSING key "%s" in %s (block %s row: %s) -- run the proof target that writes it\n' \
        "$key" "$rel" "$block" "$label" >> "$TMP/errors"
      ok=0
      break
    fi
    if [ -z "$out" ]; then out="$v"; else out="$out / $v"; fi
  done
  IFS="$oldIFS"
  [ "$ok" = 1 ] || continue
  # Escape pipe characters so a value cannot break the markdown table.
  out="$(printf '%s\n' "$out" | awk '{ gsub(/\|/, "\\|"); print }')"
  printf '| %s | %s | `%s` |\n' "$label" "$out" "$rel" >> "$TMP/$block.body"
done <<< "$SPEC"

if [ -s "$TMP/errors" ]; then
  echo "gen_doc_receipts: receipt sources are incomplete:" >&2
  cat "$TMP/errors" >&2
  echo "gen_doc_receipts: no document was changed." >&2
  exit 1
fi

if [ "$MODE" = "print" ]; then
  for b in $BLOCKS; do
    printf '%s\n' "$(marker_begin "$b")"
    cat "$TMP/$b.body"
    printf '%s\n' "$(marker_end "$b")"
    echo
  done
  exit 0
fi

inject_block() {
  local doc="$1"
  local name="$2"
  local body="$3"
  local out="$TMP/$name.doc.tmp"
  awk -v name="$name" -v bf="$body" '
    function begin() { return "<!-- RECEIPTS:BEGIN " name " -->" }
    function fini() { return "<!-- RECEIPTS:END " name " -->" }
    function emit(   line) {
      while ((getline line < bf) > 0) print line
      close(bf)
    }
    BEGIN { found = 0; inside = 0 }
    $0 == begin() { print; emit(); inside = 1; found = 1; next }
    $0 == fini() { if (inside) { print; inside = 0; next } }
    inside { next }
    { print }
    END {
      if (!found) {
        print ""
        print begin()
        emit()
        print fini()
      }
    }
  ' "$doc" > "$out"
  mv "$out" "$doc"
}

extract_block() {
  local doc="$1" name="$2" out="$3"
  awk -v name="$name" '
    function begin() { return "<!-- RECEIPTS:BEGIN " name " -->" }
    function fini() { return "<!-- RECEIPTS:END " name " -->" }
    BEGIN { seen = 0; closed = 0; inside = 0 }
    $0 == begin() { seen = 1; inside = 1; next }
    $0 == fini() { if (inside) { closed = 1; inside = 0; next } }
    inside { print }
    END { if (!seen || !closed) exit 3 }
  ' "$doc" > "$out"
}

if [ "$MODE" = "write" ]; then
  for b in $BLOCKS; do
    doc="$ROOT/$(block_doc "$b")"
    [ -f "$doc" ] || { echo "gen_doc_receipts: missing document $doc" >&2; exit 1; }
    inject_block "$doc" "$b" "$TMP/$b.body"
    echo "updated $b in $(block_doc "$b")"
  done
  exit 0
fi

# --check mode
rc=0
for b in $BLOCKS; do
  doc="$ROOT/$(block_doc "$b")"
  cur="$TMP/$b.current"
  if [ ! -f "$doc" ]; then
    echo "CHECK FAIL: missing document $doc" >&2
    rc=1
    continue
  fi
  if ! extract_block "$doc" "$b" "$cur"; then
    echo "CHECK FAIL: block $b markers missing in $(block_doc "$b") -- run bash tests/gen_doc_receipts.sh" >&2
    rc=1
    continue
  fi
  if ! diff -u "$TMP/$b.body" "$cur" > "$TMP/$b.diff"; then
    echo "CHECK FAIL: block $b in $(block_doc "$b") is stale or was edited by hand:" >&2
    sed -n '1,80p' "$TMP/$b.diff" >&2
    echo "run bash tests/gen_doc_receipts.sh to refresh it" >&2
    rc=1
  else
    echo "CHECK ok: block $b in $(block_doc "$b") matches artifacts"
  fi
done
exit "$rc"
