# Periodic Solver Round 44 Summary

The periodic BE2 solver remains a profiled, resumable production-candidate workflow. It is not fully production-validated.

Pressure is diagnostic-only.

## Profiled Run

- `case_name`: round44_profiled_n16_case
- `success`: 1
- `reason`: completed
- `conclusion`: profiled_case_completed
- `Nx`: 16
- `Ny`: 16
- `num_steps_completed`: 8
- `runtime_total`: 34.56897308333333
- `runtime_per_step`: 4.321121635416667
- `hotspot_summary`: step_total dominates available outer-wrapper timing

## Timing By Stage

- `startup_total`: 1.036757708333333
- `closure_total`: 0
- `closure_pointwise_total`: 0
- `residual_assembly_total`: 0
- `jvp_setup_total`: 0
- `gmres_total`: 0
- `newton_total`: 0
- `projection_total`: 0
- `diagnostics_total`: 0.00371075
- `export_total`: 0.03457008333333333
- `step_total`: 33.25379829166667
- `inner_solver_total`: 33.25379829166667
- `run_total`: 34.46936195833333

## N32 Resumable Long Run

- `case_name`: round44_n32_resumable_long
- `success`: 1
- `reason`: completed
- `conclusion`: n32_resumable_long_run_completed
- `total_steps_completed`: 12
- `segment_count`: 3
- `runtime_total`: 240.7725127083333
- `runtime_per_step`: 20.06437605902778
- `max_div_after_projection`: 3.684739330831708e-10
- `min_q_margin`: 0.307544504794676

## Saved N32 Trend Reader

- `source_file_count`: 8
- `run_count`: 8
- `closure_failure_count_total`: 0
- `newton_failure_count_total`: 0
- `conclusion`: n32_saved_trends_stable

## Runtime Scaling

- `grid_levels`: [8 16 32]
- `runtime_per_step`: [1.4401399 4.8960529 18.326583]
- `runtime_ratio`: [1 3.3997066 12.725558]
- `hotspot_rank`: gmres_iterations, closure_pointwise_calls, grid_runtime_growth
- `conclusion`: runtime_scaling_indicates_gmres_hotspot

## Hotspot Recommendations

- `forbidden_recommendations_detected`: 0
- `next_round_candidate`: profile analytic JVP apply and GMRES matvec allocation

## Limitations

- Profiling is mostly outer-wrapper timing in this round.
- Runtime scaling is bounded evidence, not benchmark-stable production scaling.
- The resumable n32 run is not true long-time validation.
- True large-grid, broad parameter, and Dirichlet/LGL validations remain outside this round.
