# Closure Failure Handling Policy

Closure minimization must not silently return invalid blocks.

Failure cases are reported with explicit reasons:

```text
q_not_admissible
initial_point_invalid
direction_not_descent_after_reset
line_search_failure:<reason>
accepted_point_invalid
max_iteration_reached
```

The solver diagnostics include:

```text
iter
grad_norm_initial
grad_norm_final
line_search_iterations
accepted_alpha_history
reset_count
invalid_direction_count
line_search_failure
initial_valid
final_valid
reason
```

`BE2_closure_from_qbar_periodic` projects the raw `qbar` into `Q_epsilon`
before closure solve, keeps the raw PDE state unchanged, and records aggregate
closure diagnostics:

```text
max_closure_iter
max_closure_grad_norm
closure_failure_count
closure_reset_count
closure_line_search_failure_count
```

With `closure_fail_on_error=true`, failures stop the caller with a clear error.
With `closure_fail_on_error=false`, the returned closure is marked invalid and
contains NaN blocks rather than unmarked incorrect data.
