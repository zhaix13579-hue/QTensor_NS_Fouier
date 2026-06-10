# Bounded N16 Periodic Smoke Spec

Status: Round 39 bounded smoke extension for the production-candidate periodic BE2 workflow. This is not a fully production-validated solver.

## Purpose

The `n=16` smoke case checks that the same bounded workflow used for `n=4` and `n=8` can run on a slightly larger grid with compact diagnostics. It is not a large-grid validation or long-time validation.

## Default Case

```text
Nx = 16
Ny = 16
num_steps = 4
initial_case = case_03_mixed_qv_smooth
save_lightweight = true
output_stride = 1
```

Tests may reduce `num_steps` to `2` to keep the suite bounded.

## Required Diagnostics

The helper returns:

```text
success
reason
conclusion
num_steps_completed
max_div_after_projection
min_q_margin
max_closure_iter
max_closure_grad_norm
closure_failure_count
newton_failure_count
runtime_total
threshold_check
pressure_diagnostic_only
```

## Legal Conclusions

```text
bounded_n16_smoke_passed
bounded_n16_smoke_failed
closure_failure_detected
newton_failure_detected
projection_threshold_exceeded
q_margin_threshold_exceeded
runtime_too_high
unresolved
```
