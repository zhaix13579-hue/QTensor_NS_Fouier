# Round 42 N32 Summary

Pressure is diagnostic-only.

No heavy closure blocks, dense JVP matrices, or Krylov vectors are exported.

| case_name | Nx | Ny | num_steps_requested | num_steps_completed | success | reason | conclusion | runtime_total | max_div_after_projection | min_q_margin | max_closure_iter | max_closure_grad_norm | closure_failure_count | newton_failure_count | max_newton_iterations | max_gmres_iterations | threshold_pass |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| round42_n32_archive_case | 32 | 32 | 4 | 4 | 1 | completed | n32_bounded_smoke_completed | 64.87549 | 2.631869e-10 | 0.30851495 | 8 | 9.1814779e-07 | 0 | 0 | 2 | 16 | 1 |
