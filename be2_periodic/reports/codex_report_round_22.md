# Round 22 Codex Report

## 1. 修改文件列表

- `be2_periodic/src/experiments/BE2_run_short_newton_smoke_trajectory.m`

修改说明：

- Added lightweight per-step velocity history fields:
  - `step`
  - `t`
  - `vtilde_norm`
  - `vprojected_norm`
  - `projection_correction_norm`
  - `div_before_projection`
  - `div_after_projection`
  - `div_vtilde`
  - `div_vprojected`
- Added optional experiment-only velocity residual term history under `opts.collect_velocity_term_history`.
- No residual formula was changed.
- No analytic JVP formula was changed.
- No production runner or production stepper was added.

## 2. 新增文件列表

Docs:

- `be2_periodic/docs/STRONG_REFERENCE_VELOCITY_DIAGNOSTICS_SPEC.md`
- `be2_periodic/docs/PER_STEP_VELOCITY_HISTORY_SPEC.md`
- `be2_periodic/docs/VELOCITY_RESIDUAL_TERM_SCALING_SPEC.md`

Experiment helpers:

- `be2_periodic/src/experiments/BE2_stronger_reference_velocity_experiment.m`
- `be2_periodic/src/experiments/BE2_per_step_velocity_history.m`
- `be2_periodic/src/experiments/BE2_velocity_residual_term_scaling.m`
- `be2_periodic/src/experiments/BE2_compare_startup_policies_velocity.m`
- `be2_periodic/src/experiments/BE2_velocity_reference_quality_report.m`

Tests:

- `be2_periodic/tests/test_BE2_stronger_reference_velocity_experiment.m`
- `be2_periodic/tests/test_BE2_per_step_velocity_history.m`
- `be2_periodic/tests/test_BE2_velocity_residual_term_scaling.m`
- `be2_periodic/tests/test_BE2_compare_startup_policies_velocity.m`
- `be2_periodic/tests/test_BE2_velocity_reference_quality_report.m`
- `be2_periodic/tests/test_BE2_round22_no_production_runner.m`

## 3. Stronger Reference Velocity Experiment

Added:

```matlab
report = BE2_stronger_reference_velocity_experiment(opts)
```

Default smoke settings:

- `Nx = Ny = 4`
- `T = 1e-5`
- `dt_list = [1e-5, 5e-6, 2.5e-6]`
- `dt_ref_list = [1.25e-6, 6.25e-7, 3.125e-7]`

Results:

- `v_order_last_by_reference = [1.5786665, 1.2211261, 1.0986105]`
- `q_order_last_by_reference = [2.1651459, 1.8402568, 1.7343899]`
- `v_order_variation = 0.4800559759266556`
- `q_order_variation = 0.4307559762121489`
- `v_machine_precision_plateau = false`
- `q_machine_precision_plateau = false`
- `reference_quality_conclusion = reference_still_too_weak`

Interpretation:

- Refining `dt_ref` from `min(dt)/2` to `/4` and `/8` continues to materially change the observed velocity order.
- Reference contamination remains the strongest identified uncertainty.
- This does not verify velocity second-order convergence.

## 4. `dt_ref=min(dt)/2,/4,/8` Impact

The reference-strength sequence produced:

```text
dt_ref = 1.25e-6   -> v last order ~= 1.5787
dt_ref = 6.25e-7   -> v last order ~= 1.2211
dt_ref = 3.125e-7  -> v last order ~= 1.0986
```

The direction is not a simple convergence to 2. The current smoke protocol is therefore still reference-limited for velocity-order diagnosis.

## 5. Per-Step Velocity History

Added:

```matlab
hist = BE2_per_step_velocity_history(run_output, ops, params, opts)
```

Representative `dt=1e-5`, `T=2e-5` short smoke run:

- `num_steps = 2`
- `max_div_vtilde = 0.1283046659731746`
- `max_div_vprojected = 2.445103696775255e-09`
- `min_q_margin = 0.3104437052703394`
- `max_projection_correction_norm = 0.07382942639149663`
- `has_heavy_closure_blocks = false`

Interpretation:

- Projection continues to reduce divergence strongly at each recorded step.
- q margin stays safely positive.
- The history remains lightweight and does not store closure blocks or full heavy diagnostics.

## 6. Velocity Residual Term Scaling

Added:

```matlab
scal = BE2_velocity_residual_term_scaling(report_or_runs, ops, params, opts)
```

Default term-scaling smoke settings:

- `T = 2e-5`
- `dt_list = [1e-5, 5e-6, 2.5e-6]`
- `collect_velocity_term_history = true`

Term norms:

- `rho_v_term_norm = [0.081214752, 0.081214297, 0.08121407]`
- `adv_v_term_norm = [9.7333142e-09, 2.2608659e-09, 1.130428e-09]`
- `pressure_grad_norm = [0.081215673, 0.081214758, 0.0812143]`
- `projection_correction_norm = [0.073831593, 0.073831179, 0.073830973]`
- `velocity_residual_norm = [1.7216639e-17, 1.6760218e-16, 3.8638183e-17]`

Ratios:

- `pressure_to_rho_ratio = [1.0000113, 1.0000057, 1.0000028]`
- `projection_to_velocity_ratio = [0.90909091, 0.90909091, 0.90909091]`

Dominant recorded scale:

- `dominant_term = pressure_grad_norm`

Conclusion:

- `term_scaling_conclusion = no_single_pressure_projection_dominance_detected`

Interpretation:

- Pressure-gradient and inertial velocity scales are closely matched in this smoke diagnostic.
- Projection correction is also large relative to the velocity increment scale, but not uniquely identified as the source of velocity order loss.
- The accepted velocity residual itself is near nonlinear solve tolerance.

## 7. Startup Policy Comparison

Added:

```matlab
cmp = BE2_compare_startup_policies_velocity(opts)
```

Compared:

- `constant_history`
- `first_order_startup`

Results:

- `v_last_orders = [1.5862246, 1.5862252]`
- `q_last_orders = [1.91905, 1.9198175]`
- `v_order_difference = 5.397156110920065e-07`
- `startup_policy_conclusion = startup_policy_not_dominant_in_smoke`

Interpretation:

- In this smoke setup, constant history and first-order startup give essentially identical velocity last-order values.
- Current evidence does not support startup policy as the dominant cause of the low observed velocity order.

## 8. Velocity Reference Quality Report

Added:

```matlab
qrep = BE2_velocity_reference_quality_report(strong_ref_report, startup_cmp, term_scaling, opts)
```

Summary:

- `velocity_order_conclusion = velocity_below_second_order_reference_limited`
- `reference_conclusion = reference_still_too_weak`
- `startup_conclusion = startup_policy_not_dominant_in_smoke`
- `term_scaling_conclusion = no_single_pressure_projection_dominance_detected`
- `next_recommended_action = strengthen or replace the reference solution strategy`

## 9. Velocity Order Conclusion

The Round 22 conclusion is:

```text
velocity_below_second_order_reference_limited
```

This is stronger than Round 21's unresolved conclusion in one specific way: the `/2,/4,/8` reference study shows that reference strength is still limiting the velocity-order diagnosis.

The round does not claim velocity is second order.

## 10. q Margin and Divergence Diagnostics

Per-step diagnostic:

- `min_q_margin = 0.3104437052703394`
- `max_div_vtilde = 0.1283046659731746`
- `max_div_vprojected = 2.445103696775255e-09`

Round 20/21 velocity convergence diagnostic remains:

- `q_margin_min = 0.3104464720368162`
- `max_div_after_projection = 1.13647927508573e-09`

All smoke states tested in Round 22 remained q-admissible, and projection kept velocity divergence small.

## 11. No-Production Audit

MATLAB audit:

- `production_stepper_file_count = 0`
- `production_solver_file_count = 0`
- `trajectory_runner_file_count = 0`
- `forbidden_matvec_hit_count = 0`
- `dirichlet_second_order_file_count = 0`
- `legendre_derivative_hit_count = 0`
- `legacy_recent_file_count = 0`
- `residual_mutation_inf = 0`
- `jvp_mutation_inf = 0`

Command-line audit:

- Forbidden production stepper/solver/runner files found: `0`
- Forbidden production matvec text in `src/diagnostics`, `src/experiments`, `src/jvp`, `src/residual`, `src/solver`: `0`
- Legendre/LGL derivative calls under `be2_periodic/src`: `0`
- Legacy `matlab/` files modified on 2026-06-08: `0`

Fixture hashes are unchanged:

- `BE2_coupled_directional_audit_case_v1.mat`: `80bb3e6973f7d11d833592a7049abcaa0d72145db6e3c0f3174eeff61a0055a7`
- `BE2_newton_projection_stress_diagnostics_case_v1.mat`: `320ef92c04d982360af68d376b740d413a0e572ce0afe594b46a539b9564b457`
- `BE2_newton_smoke_diagnostics_case_v1.mat`: `de422ab9e40896ff91b0d568c8faf1beafa26567a3de9bbd3ecc2ee47f7cf451`
- `BE2_newton_step_summary_case_v1.mat`: `a07f7694633b8d60bdbc37c5f58896ad888bfa950650cbcc30465fbaac0a1ea6`
- `BE2_picard_newton_step_comparison_case_v1.mat`: `f2dece4dee4f6abf4e71486160f962ad39330861888ffe4fa6eae371f799d687`
- `BE2_picard_smoke_diagnostics_case_v1.mat`: `a305d560778ffb0a7ea2e81abec6491e212c601b88e60c52dbfaa84058b0e3df`
- `BE2_residual_projection_stress_case_v1.mat`: `76f416e2b720c9ef1c518a6abb2b06823ec35c1411245c4d8e268a30d26ac8ad`
- `BE2_residual_regression_case_v1.mat`: `ced39508124b5528a059ec7e68fbe41a2c8191cb079ecc51e292b738a6a5e2ca`

## 12. 是否修改禁止文件

No forbidden files were modified or added.

Specifically:

- No production runner was added.
- No production stepper was added.
- No large-grid or long-run experiment was added.
- No Dirichlet/LGL second-order path was added.
- No legacy `../matlab/` file was modified.
- No residual/JVP core formula was modified.
- No existing fixture was modified.

## 13. 全部测试数量和结果

Executed:

```matlab
startup_be2
run_all_tests_be2
```

Result:

- `118` BE2 tests run.
- `118` passed.
- `0` failed.

Round 22-specific tests passed:

- `test_BE2_stronger_reference_velocity_experiment`
- `test_BE2_per_step_velocity_history`
- `test_BE2_velocity_residual_term_scaling`
- `test_BE2_compare_startup_policies_velocity`
- `test_BE2_velocity_reference_quality_report`
- `test_BE2_round22_no_production_runner`

## 14. 不确定问题

- Velocity second-order convergence is still not verified.
- The current smoke reference remains too weak for a clean velocity-order conclusion.
- Pressure/projection terms are large in scale, but the diagnostics do not isolate them as the unique source of the observed low velocity order.
- Startup policy does not appear dominant in the tested smoke setup, but this does not rule out startup effects in a stronger reference protocol.
- Momentum residual term scaling was inspected by norms only; no formula-level conclusion should be drawn from this round.

## 15. 下一轮建议

- Replace the self-reference strategy with an independently controlled reference, for example a manufactured-solution or forcing-based smoke experiment.
- Add a per-step final-state error history against a stronger reference, not only final-time errors.
- Add pressure-correction velocity error decomposition across every step.
- Inspect momentum residual term balance with signed contributions and componentwise velocity channels.
- Keep all of the above smoke-sized until a reliable reference protocol is established.
