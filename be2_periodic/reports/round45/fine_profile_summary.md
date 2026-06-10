# Round 45 Fine Profile Summary

Pressure is diagnostic-only.

Profiling is passive and does not change formulas.

Limitation: nested passive timers; stage fractions are diagnostic, not exclusive.

- `case_name`: round45_fine_profiled_n16_case
- `Nx`: 16
- `Ny`: 16
- `num_steps_requested`: 6
- `num_steps_completed`: 6
- `success`: 1
- `reason`: completed
- `conclusion`: fine_profiled_case_completed
- `runtime_total`: 32.82653791666667
- `runtime_per_step`: 5.471089652777778
- `max_div_after_projection`: 6.933023402403967e-11
- `min_q_margin`: 0.3083204834043133
- `max_closure_iter`: 8
- `max_closure_grad_norm`: 9.01701951470609e-07
- `closure_failure_count`: 0
- `newton_failure_count`: 0
- `mean_newton_iterations`: 2
- `mean_gmres_iterations`: 9.333333333333334
- `max_gmres_iterations`: 11
- `jvp_apply_total_time`: 15.285207625
- `jvp_apply_call_count`: 65
- `gmres_total_time`: 15.285207625
- `gmres_call_count`: 65
- `gmres_iterations_total`: 56
- `residual_eval_total_time`: 12.670934625
- `residual_eval_call_count`: 55
- `closure_total_time`: 29.56530804166668
- `closure_pointwise_total_time`: 12.25496308333333
- `closure_pointwise_call_count`: 34816
- `closure_block_assembly_time`: 8.040337625000026
- `projection_total_time`: 0.003314458333333333
- `projection_call_count`: 5
- `export_total_time`: 0.020189625
- `export_call_count`: 1
- `profile_runtime`: 1
- `profile_fine_grained`: 1
- `pressure_diagnostic_only`: 1
- `production_validated`: 0
- `hotspot_rank`: analytic_jvp_apply, gmres_operator_calls, residual_evaluation, closure_pointwise_bfgs, closure_block_assembly, export, diagnostics, projection, unknown_inner_solver

## Timing By Stage

| stage | total_time | fraction | call_count | mean_time | max_time |
| --- | --- | --- | --- | --- | --- |
| analytic_jvp_apply | 15.285207625 | 0.4656356897520834 | 65 | 0.2351570403846154 | 0.29285925 |
| gmres_operator_calls | 15.285207625 | 0.4656356897520834 | 65 | 0.2351570403846154 | 0.29285925 |
| residual_evaluation | 12.670934625 | 0.3859966791857974 | 55 | 0.2303806295454545 | 0.2811189166666667 |
| closure_pointwise_bfgs | 12.25496308333333 | 0.3733248725297726 | 34816 | 0.0003519922760608149 | 0.05734029166666667 |
| closure_block_assembly | 8.040337625000026 | 0.2449340727130957 | 34816 | 0.0002309380062327673 | 0.02517116666666667 |
| closure_total | 29.56530804166668 | 0.9006526401511199 | 135 | 0.2190022817901235 | 0.2777725 |
| projection | 0.003314458333333333 | 0.0001009688667671079 | 5 | 0.0006628916666666666 | 0.0009177499999999999 |
| export | 0.020189625 | 0.0006150397294790365 | 1 | 0.020189625 | 0.020189625 |
| diagnostics | 0.003641375 | 0.0001109277807255819 | 6 | 0.0006068958333333333 | 0.001154916666666667 |
| unknown_inner_solver | 0 | 0 | 0 | 0 | 0 |
