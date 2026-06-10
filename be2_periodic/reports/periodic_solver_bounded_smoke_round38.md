# Periodic Solver Bounded Smoke Round 38

Status: bounded production-candidate periodic BE2 solver workflow.

This is not a fully production-validated solver.

- `conclusion`: bounded_periodic_smoke_passed
- `max_div_after_projection`: 3.800380353740062e-07
- `min_q_margin`: 0.3086360899243961
- `max_closure_iter`: 9
- `max_closure_grad_norm`: 8.807957050785592e-07
- `closure_failure_count`: 0
- `newton_failure_count`: 0

| case | Nx | Ny | steps | initial_case | success | threshold_pass | min_q_margin | max_div_after_projection |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| case_A_n4_near_isotropic | 4 | 4 | 4 | case_01_near_isotropic_smooth | 1 | 1 | 0.32229989 | 3.4815832e-08 |
| case_B_n8_mixed | 8 | 8 | 4 | case_03_mixed_qv_smooth | 1 | 1 | 0.30863609 | 3.8003804e-07 |
| case_C_n8_velocity_vortex | 8 | 8 | 4 | case_02_velocity_vortex_smooth | 1 | 1 | 0.31659326 | 2.9931245e-07 |
