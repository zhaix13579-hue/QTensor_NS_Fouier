# Round 21 Codex Report

## 1. 修改文件列表

- `be2_periodic/src/experiments/BE2_temporal_convergence_smoke_experiment_v2.m`

修改说明：

- v2 convergence smoke report now retains `run_outputs` and `final_states`, so later diagnostics can compare final `v_tilde_new`, projected `v_cur`, and `p_cur`.
- No Round 04/05/06 residual formula was modified.
- No Round 10/11 analytic JVP formula was modified.

## 2. 新增文件列表

Docs:

- `be2_periodic/docs/VELOCITY_ORDER_DIAGNOSTICS_SPEC.md`
- `be2_periodic/docs/PROJECTION_EFFECT_ON_VELOCITY_ORDER.md`

Experiment helpers:

- `be2_periodic/src/experiments/BE2_velocity_error_diagnostics.m`
- `be2_periodic/src/experiments/BE2_compare_vtilde_vprojected_errors.m`
- `be2_periodic/src/experiments/BE2_temporal_convergence_velocity_diagnostics.m`
- `be2_periodic/src/experiments/BE2_startup_transient_diagnostics.m`
- `be2_periodic/src/experiments/BE2_reference_refinement_diagnostics.m`

Tests:

- `be2_periodic/tests/test_BE2_velocity_error_diagnostics.m`
- `be2_periodic/tests/test_BE2_compare_vtilde_vprojected_errors.m`
- `be2_periodic/tests/test_BE2_temporal_convergence_velocity_diagnostics.m`
- `be2_periodic/tests/test_BE2_startup_transient_diagnostics.m`
- `be2_periodic/tests/test_BE2_reference_refinement_diagnostics.m`
- `be2_periodic/tests/test_BE2_velocity_order_diagnostics_no_production_runner.m`

## 3. Velocity Component Error Diagnostics

Added:

```matlab
vdiag = BE2_velocity_error_diagnostics(state_num, state_ref, ops, params, opts)
```

The diagnostic reports total velocity error, componentwise velocity error, projected divergence, divergence error, vorticity error, velocity-gradient error, mean velocity error, and the component that dominates the velocity norm.

Synthetic component test:

- `v_l2 = 0.01527525231651947`
- `v1_l2 = 0.007071067811865476`
- `v2_l2 = 0.01414213562373095`
- `v3_l2 = 0.02121320343559642`
- `div_v_l2 = 0.06148953023596238`
- `grad_v_l2 = 0.01957890020745122`
- `v_component_dominance = v3`

Default convergence diagnostic component errors, rows are `v1,v2,v3` and columns are `dt = [1e-5, 5e-6, 2.5e-6]`:

```text
1e-7 *
  0.2591  0.1110  0.0370
  0.1683  0.0724  0.0241
  0.0620  0.0266  0.0089
```

Dominant convergence component:

```text
v1, v1, v1
```

## 4. `v_tilde` vs Projected `v` Error Comparison

Added:

```matlab
cmp = BE2_compare_vtilde_vprojected_errors(run_coarse, run_ref, ops, params, opts)
```

Round 21 default smoke settings:

- `T = 2e-5`
- `dt_list = [1e-5, 5e-6, 2.5e-6]`
- `dt_ref = 1.25e-6`
- `Nx = Ny = 4`

Final-state errors:

- `vtilde_l2 = [7.484065464367188e-07, 3.208864034564783e-07, 1.069617766574251e-07]`
- `vprojected_l2 = [1.819409091129775e-08, 7.804355002865376e-09, 2.599175860650681e-09]`
- `projection_correction_l2 = [7.48185209049698e-07, 3.207913359759487e-07, 1.069301705686862e-07]`

Observed orders:

- `vtilde_order = [1.221759516839192, 1.584967327079985]`
- `vprojected_order = [1.221118657499547, 1.586225154361692]`
- `projection_correction_order = [1.221760267784926, 1.58496620771532]`

Interpretation:

- `v_tilde` is already below second order in this smoke experiment.
- Projected `v` has nearly the same observed order as `v_tilde`.
- This does not isolate pressure projection as the sole source of velocity order loss.

## 5. Projection Correction Diagnostics

Projection divergence diagnostics:

- `div_vtilde_l2 = [0.1283084464465516, 0.1283077257568116, 0.1283073651992873]`
- `div_vprojected_l2 = [1.13647927508573e-09, 7.810563741917485e-10, 1.451082323197187e-10]`
- Projection reduces divergence in every compared final state.

Because the correction error has essentially the same observed order as `v_tilde`, the current evidence points to a coupled velocity/startup/reference issue rather than a purely post-projection issue.

## 6. Startup Transient Diagnostics

Added:

```matlab
sdiag = BE2_startup_transient_diagnostics(opts)
```

Compared short windows:

- `T_list = [2e-5, 4e-5]`
- `q_orders_last = [1.9198175, 1.6999122]`
- `v_orders_last = [1.586225154361692, 1.585194469124302]`
- `combined_qv_orders_last = [1.5862252, 1.5851945]`
- `v_order_improvement = -0.0010306852373900277`
- `startup_transient_suspected = false`

Conclusion:

- The velocity order did not improve when the short time window was doubled.
- Startup transient remains possible in principle, but this specific small-window test did not identify it as the dominant cause.

## 7. Reference Refinement Diagnostics

Added:

```matlab
rdiag = BE2_reference_refinement_diagnostics(opts)
```

Compared reference strengths:

- `dt_ref_values = [1.25e-6, 6.25e-7]`
- `q_orders_last = [1.9198175, 1.5451836]`
- `v_orders_last = [1.586225154361692, 1.223759454812298]`
- `v_order_difference = 0.36246569954939356`
- `reference_sensitivity_detected = true`

Conclusion:

- The velocity observed order changes materially when the reference is refined.
- Round 20/21 default reference is useful for smoke diagnostics, but not strong enough to close the velocity-order question.

## 8. Velocity-Focused Convergence Conclusion

Added:

```matlab
report = BE2_temporal_convergence_velocity_diagnostics(opts)
```

Allowed conclusion categories are fixed to:

- `velocity_appears_second_order`
- `velocity_below_second_order_projection_effect_suspected`
- `velocity_below_second_order_startup_transient_suspected`
- `velocity_below_second_order_reference_not_strong_enough`
- `velocity_below_second_order_unresolved`
- `non_informative_machine_precision`

Default Round 21 conclusion:

```text
velocity_below_second_order_unresolved
```

Reason:

- `v_l2` orders remain `[1.221118657499547, 1.586225154361692]`, below second order.
- `v_tilde` and projected `v` show nearly the same order, so projection is not isolated as the only cause.
- The `T = 4e-5` startup-window test does not improve velocity order.
- Reference refinement changes the observed velocity order, so reference strength remains an active uncertainty.

This round does not claim velocity second-order convergence.

## 9. q Margin and Divergence Diagnostics

Velocity-focused convergence diagnostics:

- `q_margin_min = 0.3104464720368162`
- `max_div_after_projection = 1.13647927508573e-09`

Round 20 v2 convergence run-level diagnostic retained:

- `min_q_margin = 0.3104464720368162`
- `max_div_after_projection = 4.545917100342918e-09`

All tested states remain q-admissible, and projected velocity divergence remains small on the smoke grid.

## 10. No-Production Audit

Independent command-line audit:

- Forbidden production stepper/solver/runner files found: `0`
- Forbidden finite-difference matvec text in `src/diagnostics`, `src/experiments`, `src/jvp`, `src/residual`, `src/solver`: `0`
- Legendre/LGL derivative calls under `be2_periodic/src`: `0`
- Legacy `matlab/` files modified on 2026-06-08: `0`

Fixture hashes are unchanged for all existing `.mat` fixtures:

- `BE2_coupled_directional_audit_case_v1.mat`: `80bb3e6973f7d11d833592a7049abcaa0d72145db6e3c0f3174eeff61a0055a7`
- `BE2_newton_projection_stress_diagnostics_case_v1.mat`: `320ef92c04d982360af68d376b740d413a0e572ce0afe594b46a539b9564b457`
- `BE2_newton_smoke_diagnostics_case_v1.mat`: `de422ab9e40896ff91b0d568c8faf1beafa26567a3de9bbd3ecc2ee47f7cf451`
- `BE2_newton_step_summary_case_v1.mat`: `a07f7694633b8d60bdbc37c5f58896ad888bfa950650cbcc30465fbaac0a1ea6`
- `BE2_picard_newton_step_comparison_case_v1.mat`: `f2dece4dee4f6abf4e71486160f962ad39330861888ffe4fa6eae371f799d687`
- `BE2_picard_smoke_diagnostics_case_v1.mat`: `a305d560778ffb0a7ea2e81abec6491e212c601b88e60c52dbfaa84058b0e3df`
- `BE2_residual_projection_stress_case_v1.mat`: `76f416e2b720c9ef1c518a6abb2b06823ec35c1411245c4d8e268a30d26ac8ad`
- `BE2_residual_regression_case_v1.mat`: `ced39508124b5528a059ec7e68fbe41a2c8191cb079ecc51e292b738a6a5e2ca`

## 11. 是否修改禁止文件

No forbidden files were modified or added.

Specifically:

- No production runner was added.
- No production stepper was added.
- No Dirichlet/LGL second-order path was added.
- No legacy `../matlab/` file was modified.
- No residual/JVP core formula was modified.
- No existing fixture was modified.

## 12. 全部测试数量和结果

Executed:

```matlab
startup_be2
run_all_tests_be2
```

Result:

- `112` BE2 tests run.
- `112` passed.
- `0` failed.

Round 21-specific tests passed:

- `test_BE2_velocity_error_diagnostics`
- `test_BE2_compare_vtilde_vprojected_errors`
- `test_BE2_temporal_convergence_velocity_diagnostics`
- `test_BE2_startup_transient_diagnostics`
- `test_BE2_reference_refinement_diagnostics`
- `test_BE2_velocity_order_diagnostics_no_production_runner`

## 13. 不确定问题

- Velocity second-order convergence is not verified.
- The low velocity order is not isolated to projection, because `v_tilde` and projected `v` have nearly matching orders.
- The short-window startup transient check did not explain the low velocity order.
- Reference refinement materially changes velocity order, so a stronger or independently validated reference is needed.
- Pressure remains diagnostic-only and low pressure/grad-pressure order is not used as the primary q/v criterion.

## 14. 下一轮建议

- Add a stronger reference strategy that remains smoke-sized but reduces reference contamination, for example one more refinement level with cached diagnostics or a manufactured low-amplitude case.
- Compare first-order startup against an alternative second-order-consistent startup surrogate without changing residual/JVP formulas.
- Track per-step `v_tilde`, projection correction, pressure correction, and divergence histories, not only final-state errors.
- Add a diagnostic that separates velocity equation residual terms by temporal scaling across dt.
- If reference sensitivity remains, design a manufactured-solution or forcing-based accuracy experiment before making any production convergence claim.
