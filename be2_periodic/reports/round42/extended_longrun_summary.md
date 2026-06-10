# Round 42 Extended Long-Run Summary

Pressure is diagnostic-only.

No heavy closure blocks, dense JVP matrices, or Krylov vectors are exported.

| case_name | Nx | Ny | num_steps_requested | num_steps_completed | success | reason | conclusion | runtime_total | max_div_after_projection | min_q_margin | max_closure_iter | max_closure_grad_norm | closure_failure_count | newton_failure_count | max_newton_iterations | max_gmres_iterations | threshold_pass |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| round42_extended_bounded_long | 8 | 8 | 32 | 32 | 1 | completed | extended_bounded_long_run_passed | 46.084475 | 3.8003804e-07 | 0.30510084 | 9 | 9.9619538e-07 | 0 | 0 | 2 | 9 | 1 |
