# Periodic BE2 Research Case

This is one production-candidate periodic BE2 run. It is not a fully production-validated solver claim.

Pressure is diagnostic-only.

## Run

- `case_name`: research_case_case_03_mixed_qv_smooth_n16_dt0p0005_steps6
- `success`: true
- `reason`: completed
- `conclusion`: research_case_completed_with_thresholds
- `Nx`: 16
- `Ny`: 16
- `dt`: 0.0005
- `num_steps_requested`: 6
- `num_steps_completed`: 6
- `final_step`: 6
- `final_time`: 0.003
- `initial_case`: case_03_mixed_qv_smooth
- `startup_policy`: full_parameter_first_order_startup
- `closure_mode`: production

## Diagnostics

- `max_residual_reduction_ratio`: 3.016867315086378e-08
- `max_div_after_projection`: 3.635455623159194e-11
- `min_q_margin`: 0.3086769642455423
- `max_closure_iter`: 8
- `max_closure_grad_norm`: 9.043212075486121e-07
- `closure_failure_count`: 0
- `newton_failure_count`: 0
- `runtime_total`: 5.168013791666667
- `threshold_pass`: true
- `threshold_fail_reasons`: 
- `threshold_warnings`: 
- `max_abs_pressure_mean`: 7.995991022080595e-19
- `final_state_finite`: true
- `final_q_l2`: 0.468103164905262
- `final_v_l2`: 0.7890694936958267
- `final_p_l2`: 0.09999560113716624
- `final_pressure_mean`: -2.066760391300493e-19

## Flags

- `production_candidate`: true
- `production_validated`: false
- `pressure_diagnostic_only`: true
- `uses_finite_difference_jvp`: false
- `uses_residual_differencing_matvec`: false
- `use_step_local_closure_cache`: true
- `use_step_local_derivative_cache`: true
- `use_round53_pointwise_closure_blocks`: true
- `use_closure_parfor`: false
- `closure_parallel_backend`: serial
- `save_lightweight`: true
- `output_stride`: 1
- `record_closure_diagnostics`: true
- `save_heavy_closure_blocks`: false

## Artifacts

- `output_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/research_cases/research_case_case_03_mixed_qv_smooth_n16_dt0p0005_steps6.mat
- `md_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/research_cases/research_case_case_03_mixed_qv_smooth_n16_dt0p0005_steps6_summary.md
- `csv_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/research_cases/research_case_case_03_mixed_qv_smooth_n16_dt0p0005_steps6_summary.csv

## Non-Claims

- fully production-validated solver
- pressure second-order accuracy
- Dirichlet/LGL second-order solver completion
- all-parameter-regime validation
- large-grid long-time validation
- benchmark-stable speedup from Round 53 pointwise blocks
