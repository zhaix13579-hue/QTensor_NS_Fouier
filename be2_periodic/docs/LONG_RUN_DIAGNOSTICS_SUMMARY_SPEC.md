# Long Run Diagnostics Summary Spec

Status: Round 41 diagnostics summary for bounded long-run histories.

## Series

`BE2_periodic_long_run_diagnostics_summary` reports:

```text
steps
times
q_margin_min_series
div_after_projection_series
newton_iterations_series
gmres_iterations_series
closure_iter_series
closure_grad_norm_series
residual_reduction_ratio_series
```

## Aggregates

```text
min_q_margin
max_div_after_projection
max_newton_iterations
max_gmres_iterations
max_closure_iter
max_closure_grad_norm
closure_failure_count
newton_failure_count
monotone_time
all_finite
pressure_diagnostic_only
```

The summary is diagnostic only and does not change pass/fail math.
