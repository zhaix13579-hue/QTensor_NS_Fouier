# Periodic Runner Diagnostics Spec

Status: production-candidate periodic solver diagnostics. It is not yet a fully production-validated solver.

## Per-Step Diagnostics

`BE2_collect_step_diagnostics` stores a compact step record:

```text
time
step
success
reason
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

The stepper also exposes detailed `step_info` fields, including `div_before_projection`, `q_admissible`, `closure`, `used_analytic_jvp`, and `used_second_order_projection`.

## Run Summary

`BE2_periodic_solver_summary` reduces the history to:

```text
history_length
max_residual_reduction_ratio
max_div_after_projection
min_q_margin
max_closure_iter
max_closure_grad_norm
closure_failure_count
closure_reset_count
closure_line_search_failure_count
failed_step_count
final_time
final_step
```

`run_info` adds run-level status:

```text
success
reason
num_steps_completed
max_residual_reduction_ratio
max_div_after_projection
min_q_margin
max_closure_iter
max_closure_grad_norm
closure_failure_count
newton_failure_count
runtime_total
```

Diagnostics are lightweight by default. Heavy closure blocks, dense JVP matrices, and Krylov vectors are not saved by the standard output path.
