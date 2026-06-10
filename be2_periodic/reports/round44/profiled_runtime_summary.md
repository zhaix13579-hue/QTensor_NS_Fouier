# Round 44 Profiled Runtime Summary

Pressure is diagnostic-only.

No heavy closure blocks, dense JVP matrices, or Krylov vectors are exported.

Profiling limitation: outer wrapper timing; fine closure/GMRES/JVP split is approximate.

- `case_name`: round44_profiled_n16_case
- `Nx`: 16
- `Ny`: 16
- `num_steps_requested`: 8
- `num_steps_completed`: 8
- `success`: 1
- `reason`: completed
- `conclusion`: profiled_case_completed
- `runtime_total`: 34.56897308333333
- `runtime_per_step`: 4.321121635416667
- `max_div_after_projection`: 7.89278202930565e-11
- `min_q_margin`: 0.3080793922728172
- `max_closure_iter`: 8
- `max_closure_grad_norm`: 9.01701951470609e-07
- `closure_failure_count`: 0
- `newton_failure_count`: 0
- `mean_newton_iterations`: 2
- `mean_gmres_iterations`: 9.25
- `max_gmres_iterations`: 11
- `profile_runtime`: 1
- `pressure_diagnostic_only`: 1
- `production_validated`: 0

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

## Timing Fraction By Stage

- `startup_total`: 0.03007765880861297
- `closure_total`: 0
- `closure_pointwise_total`: 0
- `residual_assembly_total`: 0
- `jvp_setup_total`: 0
- `gmres_total`: 0
- `newton_total`: 0
- `projection_total`: 0
- `diagnostics_total`: 0.0001076535737587938
- `export_total`: 0.001002922055102782
- `step_total`: 0.9647349530827974
- `inner_solver_total`: 0.9647349530827974
- `run_total`: 1
