# Round 35 L2 Verification Summary

## Verification Purpose
This report summarizes the controlled full BE2 continuous-forced manufactured L2 verification workflow.

## Primary Metrics
`q_l2`, `v_l2`, `vtilde_l2`, and `combined_qv_l2 = sqrt(q_l2^2 + v_l2^2)`.

## Pressure Diagnostic-Only Policy
Pressure diagnostics are reported as `p_zero_mean_l2` and `gradp_l2`. They are not used in the primary L2 pass/fail criterion.

## Manufactured Case Family
# Primary L2 Acceptance Table

| case_name | primary_L2_pass | q_L2_pass | v_L2_pass | combined_qv_L2_pass | last_valid_order_q | last_valid_order_v | last_valid_order_combined_qv | reason |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| case_01_small_amplitude_q_dominated | true | true | true | true | 2.002041728 | 2.000205826 | 2.00025856 | primary_q_v_combined_L2_orders_pass |
| case_02_velocity_dominated | true | true | true | true | 1.999761354 | 2.000203283 | 2.000203269 | primary_q_v_combined_L2_orders_pass |
| case_03_mixed_qv_coupled | true | true | true | true | 2.001111464 | 2.000203028 | 2.000203305 | primary_q_v_combined_L2_orders_pass |


## Exact-History Body-Scheme Check
Primary control case: `case_03_mixed_qv_coupled`.
Observed combined q/v L2 orders: `[1.999853712 1.996916492]`.

## Complete Scheme With Full-Parameter Startup
Primary case: `case_03_mixed_qv_coupled`.
Observed q L2 orders: `[2.000430323 2.001111464]`.
Observed v L2 orders: `[2.000405386 2.000203028]`.
Observed vtilde L2 orders: `[2.00040742 2.000203532]`.
Observed combined q/v L2 orders: `[2.000405394 2.000203305]`.

## Case-Family Acceptance
# Primary L2 Acceptance Table

| case_name | primary_L2_pass | q_L2_pass | v_L2_pass | combined_qv_L2_pass | last_valid_order_q | last_valid_order_v | last_valid_order_combined_qv | reason |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| case_01_small_amplitude_q_dominated | true | true | true | true | 2.002041728 | 2.000205826 | 2.00025856 | primary_q_v_combined_L2_orders_pass |
| case_02_velocity_dominated | true | true | true | true | 1.999761354 | 2.000203283 | 2.000203269 | primary_q_v_combined_L2_orders_pass |
| case_03_mixed_qv_coupled | true | true | true | true | 2.001111464 | 2.000203028 | 2.000203305 | primary_q_v_combined_L2_orders_pass |


## Higher Spatial Smoke
The workflow keeps `examples/run_BE2_L2_verification_n31.m` as a manual higher-resolution verification script. The `n=31` run is not part of the default test suite.

## Pressure Diagnostics
# Pressure Diagnostic-Only Table

| case_name | dt | p_zero_mean_l2 | gradp_l2 | p_zero_mean_order | gradp_order | diagnostic_only |
| --- | --- | --- | --- | --- | --- | --- |
| case_01_small_amplitude_q_dominated | 0.001 | 3.507666613e-07 | 3.50766661e-07 | NaN | NaN | true |
| case_01_small_amplitude_q_dominated | 0.0005 | 1.743498627e-07 | 1.743498622e-07 | 1.008526405 | 1.008526407 | true |
| case_01_small_amplitude_q_dominated | 0.00025 | 8.691556485e-08 | 8.691556404e-08 | 1.004298765 | 1.004298774 | true |
| case_02_velocity_dominated | 0.001 | 1.030368776e-07 | 1.030368733e-07 | NaN | NaN | true |

## Q Margin And Divergence Diagnostics
# Solver And Projection Diagnostics Table

| case_name | max_div_after_projection | min_q_distance_to_lower | max_qbar_projection_count | max_forcing_projection_count | solver_success_all | max_residual_reduction_ratio |
| --- | --- | --- | --- | --- | --- | --- |
| case_01_small_amplitude_q_dominated | 6.932138952e-14 | 0.3320000061 | 0 | 0 | true | 1.267879306e-10 |
| case_02_velocity_dominated | 6.591036142e-14 | 0.333000001 | 0 | 0 | true | 3.407998156e-10 |
| case_03_mixed_qv_coupled | 5.670038976e-14 | 0.3326666701 | 0 | 0 | true | 3.23320086e-10 |


## Solver Diagnostics
Primary acceptance reason: `primary_q_v_combined_L2_orders_pass`.
Primary L2 pass: `1`.

## Reproducibility Commands
```matlab
startup_be2
report = BE2_complete_scheme_full_parameter_startup_L2_experiment(opts);
summary = BE2_l2_verification_report_summary(report);
exports = BE2_export_l2_verification_tables(report, opts);
```

## Limitations
This is an experiment/reporting workflow for controlled manufactured periodic L2 verification. It is not production-grade validation.

## Conclusion
In the controlled full BE2 continuous-forced manufactured verification, the complete scheme with full-parameter first-order startup demonstrates second-order temporal accuracy in the L2 norm for q, projected velocity v, and combined q/v metrics. Pressure is reported as a diagnostic variable and is not used in the primary L2 accuracy conclusion.
