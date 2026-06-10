# Periodic Solver Round 45 Summary

The periodic BE2 solver is a medium-grid-bounded, resumable, passively-profiled, diagnostics-exportable production-candidate workflow.

It is not fully production-validated.

Pressure is diagnostic-only.

## Fine Profiled Run

- `case_name`: round45_fine_profiled_n16_case
- `success`: 1
- `reason`: completed
- `conclusion`: fine_profiled_case_completed
- `Nx`: 16
- `Ny`: 16
- `num_steps_completed`: 6
- `runtime_total`: 32.82653791666667
- `runtime_per_step`: 5.471089652777778
- `hotspot_rank`: analytic_jvp_apply, gmres_operator_calls, residual_evaluation, closure_pointwise_bfgs, closure_block_assembly, export, diagnostics, projection, unknown_inner_solver

## Fine Timing Summary

- `jvp_apply_total_time`: 15.285207625
- `jvp_apply_call_count`: 65
- `gmres_total_time`: 15.285207625
- `gmres_call_count`: 65
- `residual_eval_total_time`: 12.670934625
- `residual_eval_call_count`: 55
- `closure_total_time`: 29.56530804166668
- `closure_pointwise_total_time`: 12.25496308333333
- `closure_block_assembly_time`: 8.040337625000026
- `projection_total_time`: 0.003314458333333333
- `export_total_time`: 0.020189625

## Profile On/Off Equivalence

- `success`: 1
- `reason`: profile_on_off_equivalent
- `q_l2`: 0
- `v_l2`: 0
- `combined_qv_l2`: 0
- `p_zero_mean_l2`: 0

## Hotspot Report

- `conclusion`: fine_profile_indicates_jvp_gmres_hotspot
- `hotspot_rank`: analytic_jvp_apply, gmres_operator_calls, residual_evaluation, closure_pointwise_bfgs, closure_block_assembly, export, diagnostics, projection, unknown_inner_solver
- `forbidden_recommendations_detected`: 0

## Status

- `production_validated`: false
- `pressure_diagnostic_only`: true
- `formula_change`: false
