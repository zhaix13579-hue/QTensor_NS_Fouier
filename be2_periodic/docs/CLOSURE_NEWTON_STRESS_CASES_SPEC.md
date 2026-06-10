# Closure Newton Stress Cases Spec

Status: Round 40 bounded closure/Newton stress smoke cases. This is not a replacement for broad robustness validation.

## Cases

```text
stress_01_moderate_q_amplitude
stress_02_near_boundary_but_admissible_q
stress_03_velocity_vortex_stronger
stress_04_mixed_qv_with_tighter_newton_tol
```

The near-boundary case must stay inside the admissible q region. If a case becomes inadmissible it must fail explicitly.

## Diagnostics

The stress suite records:

```text
max_closure_iter
max_closure_grad_norm
closure_reset_count
closure_line_search_failure_count
closure_failure_count
newton_failure_count
min_q_margin
max_div_after_projection
conclusion
```

Legal conclusions:

```text
bounded_stress_suite_passed
closure_near_failure_detected
newton_near_failure_detected
stress_case_failed
unresolved
```
