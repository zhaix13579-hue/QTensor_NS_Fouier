# Stress Matrix Summary

Pressure is diagnostic-only.

| case_name | initial_condition | parameter_regime | newton_tolerance | success | reason | conclusion | num_steps_completed | max_div_after_projection | min_q_margin | max_closure_iter | max_closure_grad_norm | closure_reset_count | closure_line_search_failure_count | closure_failure_count | newton_failure_count | runtime_total |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| case_01 | baseline_mixed | default | default | 1 | completed | bounded_long_run_passed | 3 | 1.5641984e-07 | 0.30948098 | 8 | 8.385219e-07 | 30 | 0 | 0 | 0 | 0.95622229 |
| case_02 | near_boundary_admissible_q | default | default | 1 | completed | bounded_long_run_passed | 3 | 7.2573783e-07 | 0.096397304 | 12 | 7.6847423e-07 | 64 | 0 | 0 | 0 | 1.0885231 |
| case_03 | stronger_velocity_vortex | default | default | 1 | completed | bounded_long_run_passed | 3 | 2.2779099e-07 | 0.30916255 | 8 | 7.3218621e-07 | 30 | 0 | 0 | 0 | 0.89818621 |
| case_04 | baseline_mixed | eta_half | default | 1 | completed | bounded_long_run_passed | 3 | 1.5752726e-07 | 0.30948098 | 8 | 8.3852345e-07 | 30 | 0 | 0 | 0 | 0.85779329 |
| case_05 | baseline_mixed | rho_s_half | default | 1 | completed | bounded_long_run_passed | 3 | 3.1088052e-07 | 0.30948097 | 8 | 8.3852179e-07 | 30 | 0 | 0 | 0 | 0.98685588 |
| case_06 | baseline_mixed | c_one_point_five | default | 1 | completed | bounded_long_run_passed | 3 | 2.2064221e-07 | 0.309481 | 8 | 8.3891959e-07 | 30 | 0 | 0 | 0 | 0.87295308 |
| case_07 | near_boundary_admissible_q | default | tighter | 1 | completed | bounded_long_run_passed | 3 | 7.2573783e-07 | 0.096397304 | 12 | 7.6847423e-07 | 64 | 0 | 0 | 0 | 1.1453107 |
| case_08 | stronger_velocity_vortex | c_one_point_five | default | 1 | completed | bounded_long_run_passed | 3 | 3.2738894e-07 | 0.30916259 | 8 | 7.3597875e-07 | 29 | 0 | 0 | 0 | 1.0754656 |
