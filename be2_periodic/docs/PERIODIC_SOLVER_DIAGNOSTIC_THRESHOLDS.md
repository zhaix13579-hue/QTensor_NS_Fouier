# Periodic Solver Diagnostic Thresholds

Status: bounded diagnostic policy for the production-candidate periodic workflow. It is not a fully production-validated solver.

Default pass/fail thresholds:

```text
solver_success == true
max_div_after_projection <= 1e-6
min_q_margin >= 1e-6
closure_failure_count == 0
newton_failure_count == 0
final state is finite
```

Default warnings:

```text
max_closure_grad_norm > 1e-5
max_closure_iter > 80
max_residual_reduction_ratio > 1e-6
abs(pressure_mean) > 1e-10
```

Pressure mean is a gauge diagnostic only. Pressure accuracy is not part of the primary q/v pass/fail policy.
