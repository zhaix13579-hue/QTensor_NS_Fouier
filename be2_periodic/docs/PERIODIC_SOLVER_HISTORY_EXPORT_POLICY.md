# Periodic Solver History Export Policy

Status: diagnostics export for bounded production-candidate periodic runs. It is not a fully production-validated solver.

The standard export helper is:

```matlab
exports = BE2_export_periodic_run_history(result, run_info, opts);
```

It writes:

```text
periodic_solver_history.csv
periodic_solver_history.md
periodic_solver_run_info.md
```

The history table includes:

```text
step
time
newton_iterations
gmres_iterations
initial_residual_norm
final_residual_norm
residual_reduction_ratio
q_margin_min
qbar_projection_count
div_after_projection
pressure_mean
closure_max_iter
closure_max_grad_norm
closure_reset_count
closure_failure_count
closure_line_search_failure_count
runtime
```

Pressure is marked diagnostic-only. The export does not write closure heavy blocks, dense JVP artifacts, or GMRES Krylov vectors.
