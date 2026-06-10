# Round 20 Codex Report

## 1. 修改文件列表

- `be2_periodic/src/diagnostics/BE2_check_smoke_production_boundary.m`
- `be2_periodic/src/experiments/BE2_estimate_temporal_order.m`

修改说明：

- Boundary audit now scans `src/experiments` for forbidden production numerical paths.
- Temporal order estimator now supports arbitrary error fields, including v2 fields such as `combined_qv_l2`, `p_zero_mean_l2`, and `gradp_l2`.

No residual or analytic JVP formulas were modified.

## 2. 新增文件列表

Docs:

- `be2_periodic/docs/TEMPORAL_CONVERGENCE_PROTOCOL_V2.md`
- `be2_periodic/docs/PRESSURE_ERROR_DIAGNOSTICS_SPEC.md`
- `be2_periodic/docs/FIRST_ORDER_STARTUP_FOR_SECOND_ORDER.md`
- `be2_periodic/docs/VELOCITY_FOCUSED_CONVERGENCE_CRITERIA.md`

Experiment helpers:

- `be2_periodic/src/experiments/BE2_pressure_error_diagnostics.m`
- `be2_periodic/src/experiments/BE2_step1_startup_newton_smoke.m`
- `be2_periodic/src/experiments/BE2_make_first_order_startup_state.m`
- `be2_periodic/src/experiments/BE2_reference_solution_strategy.m`
- `be2_periodic/src/experiments/BE2_compute_state_error_norms_v2.m`
- `be2_periodic/src/experiments/BE2_temporal_convergence_smoke_experiment_v2.m`
- `be2_periodic/src/experiments/BE2_convergence_report_schema_v2.m`

Tests:

- `be2_periodic/tests/test_BE2_pressure_error_diagnostics.m`
- `be2_periodic/tests/test_BE2_first_order_startup_state.m`
- `be2_periodic/tests/test_BE2_state_error_norms_v2.m`
- `be2_periodic/tests/test_BE2_reference_solution_strategy.m`
- `be2_periodic/tests/test_BE2_temporal_convergence_smoke_experiment_v2.m`
- `be2_periodic/tests/test_BE2_convergence_protocol_v2_no_production_runner.m`

## 3. 一阶启动策略说明

Added:

```matlab
[state1, startup_info] = BE2_step1_startup_newton_smoke(state0, ops, params, opts)
[state1, startup_info] = BE2_make_first_order_startup_state(state0, ops, params, opts)
```

The startup helper is explicitly smoke-only. It uses duplicated initial history and existing Newton smoke machinery to construct first-step history:

```matlab
state1.q_prev = q0;
state1.q_cur  = q1;
state1.v_prev = v0;
state1.v_cur  = v1;
state1.p_cur  = p1;
state1.t_cur  = dt;
state1.step   = 1;
```

Startup diagnostics:

- q min lambda: `-0.02288532616346023`
- q distance to lower: `0.3104480071698731`
- div after projection: `8.963527090674658e-09`
- pressure mean: `9.094947017729282e-13`
- residual reduction ratio: `2.912066714199067e-09`
- startup success: `true`

## 4. Pressure Error Diagnostics

Added:

```matlab
perr = BE2_pressure_error_diagnostics(p_num, p_ref, ops, params, opts)
```

Outputs:

- `raw_l2`
- `zero_mean_l2`
- `gradient_l2`
- `raw_linf`
- `zero_mean_linf`
- `gradient_linf`
- `mean_num`
- `mean_ref`
- `gauge_shift`
- warning fields

Test checks:

- Constant pressure shift gives near-zero zero-mean pressure error.
- Constant pressure shift gives near-zero pressure-gradient error.
- Known sine perturbation gives expected pressure and grad-pressure norms.

Representative diagnostics:

- constant `zero_mean_l2`: `4.655872569288575e-16`
- constant `gradient_l2`: `8.81149861847482e-17`
- gauge shift: `3`
- sine `zero_mean_l2`: `0.02121320343559642`
- sine `gradient_l2`: `0.015`

## 5. Reference Solution Strategy

Added:

```matlab
strategy = BE2_reference_solution_strategy(dt_list, T, opts)
```

Default behavior:

- comparison `dt_list = [1e-5, 5e-6, 2.5e-6]`
- `dt_ref = min(dt_list)/2 = 1.25e-6`
- `reference_quality = "stronger_smoke_reference"`

Step counts:

- `dt = 1e-5`: 2 steps
- `dt = 5e-6`: 4 steps
- `dt = 2.5e-6`: 8 steps
- `dt_ref = 1.25e-6`: 16 steps

The strategy rejects dt values that do not divide `T`.

## 6. dt_list, dt_ref, T

V2 smoke experiment defaults:

- `Nx = Ny = 4`
- `T = 2.0e-5`
- `dt_list = [1e-5, 5e-6, 2.5e-6]`
- `dt_ref = 1.25e-6`
- startup policy: `first_order_startup`
- primary metric: `combined_qv_l2`

## 7. q/v/p/gradp/combined_qv Errors

V2 errors against extra-fine reference:

- `q_l2 = [1.046116317561894e-11, 2.920644413022578e-12, 7.718910876513275e-13]`
- `v_l2 = [1.819409091129775e-08, 7.804355002865376e-09, 2.599175860650681e-09]`
- `combined_qv_l2 = [1.819409391875568e-08, 7.804355549365599e-09, 2.599175975266981e-09]`
- `p_zero_mean_l2 = [98301.21473662891, 84258.18405997728, 56172.1227066523]`
- `gradp_l2 = [69626.36596020068, 59679.74225160745, 39786.49483440612]`

`combined_qv_l2` is computed as:

```matlab
sqrt(q_l2^2 + v_l2^2)
```

Pressure does not enter this primary combined norm.

## 8. Observed Orders

Observed orders:

- q L2: `[1.840684647030438, 1.919817515999773]`
- v L2: `[1.221118657499547, 1.586225154361692]`
- combined q/v L2: `[1.221118794950246, 1.586225191767690]`
- pressure zero-mean L2: `[0.2223924213362827, 0.5849625007211363]`
- grad-pressure L2: `[0.2223924213362819, 0.5849625007211143]`

The pressure/grad-pressure orders remain visibly lower and are reported separately.

## 9. Primary q/v Convergence Conclusion

Primary q/v result:

- q error decreases monotonically and shows near-second-order trend on this smoke case.
- velocity error decreases monotonically but observed order is below two in this short smoke experiment.
- `combined_qv_l2` follows the velocity trend because velocity dominates q/v combined error.
- `is_velocity_informative = true`

This is a velocity-focused smoke diagnostic only. It is not a production-grade second-order validation.

## 10. Pressure 降阶说明

Pressure diagnostics:

- `p_zero_mean_l2` remains large relative to q/v errors.
- pressure observed order is about `0.22` then `0.585`.
- grad-pressure observed order is about `0.22` then `0.585`.

V2 report note:

```text
pressure is diagnostic-only in this protocol; lower pressure order or large pressure error does not by itself fail q/v convergence
```

This matches the Round 20 protocol: pressure is separated from the primary q/v convergence decision.

## 11. Informative / Reference Quality 判断

V2 summary:

- `is_velocity_informative = true`
- `is_pressure_informative = true`
- `reference_quality = stronger_smoke_reference`
- notes: `velocity-focused smoke convergence is informative; this is not a production-grade second-order validation`

Pressure informative here only means pressure diagnostics are finite and monotone in this smoke run. It does not make pressure a primary acceptance metric.

## 12. q Margin 与 Divergence Diagnostics

V2 run summary:

- min q margin to lower bound: `0.31044647203681619`
- max divergence after projection: `4.5459171003429183e-09`
- max residual reduction ratio in post-startup short runs: `2.1105385325450570e-15`

All q states remained admissible in the v2 smoke experiment.

## 13. No-Production Audit

Audit results:

- smoke trajectory helper count: `1`
- production stepper file count: `0`
- production solver file count: `0`
- production trajectory runner file count: `0`
- forbidden matvec hit count: `0`
- Dirichlet/LGL second-order file count: `0`
- Legendre/LGL derivative hit count: `0`
- legacy recent file count: `0`
- residual mutation inf: `0`
- JVP mutation inf: `0`

Boundary audit:

- `passed = true`
- `has_production_stepper = false`
- `has_production_solver = false`
- `has_trajectory_runner = false`
- `has_forbidden_matvec = false`
- `calls_legendre_lgl_derivatives = false`

## 14. 是否修改禁止文件

否。

No changes were made to:

- Round 04/05/06 residual formulas；
- Round 10/11 analytic JVP formulas；
- existing fixtures；
- `../matlab/`；
- q/v shape convention；
- coupled unknown packing order。

No production runner, production stepper, production Newton-GMRES solver, large-grid run, long simulation, or Dirichlet/LGL second-order path was added.

Fixture hashes remain unchanged:

- `BE2_coupled_directional_audit_case_v1.mat`: `80bb3e6973f7d11d833592a7049abcaa0d72145db6e3c0f3174eeff61a0055a7`
- `BE2_newton_projection_stress_diagnostics_case_v1.mat`: `320ef92c04d982360af68d376b740d413a0e572ce0afe594b46a539b9564b457`
- `BE2_newton_smoke_diagnostics_case_v1.mat`: `de422ab9e40896ff91b0d568c8faf1beafa26567a3de9bbd3ecc2ee47f7cf451`
- `BE2_newton_step_summary_case_v1.mat`: `a07f7694633b8d60bdbc37c5f58896ad888bfa950650cbcc30465fbaac0a1ea6`
- `BE2_picard_newton_step_comparison_case_v1.mat`: `f2dece4dee4f6abf4e71486160f962ad39330861888ffe4fa6eae371f799d687`
- `BE2_picard_smoke_diagnostics_case_v1.mat`: `a305d560778ffb0a7ea2e81abec6491e212c601b88e60c52dbfaa84058b0e3df`
- `BE2_residual_projection_stress_case_v1.mat`: `76f416e2b720c9ef1c518a6abb2b06823ec35c1411245c4d8e268a30d26ac8ad`
- `BE2_residual_regression_case_v1.mat`: `ced39508124b5528a059ec7e68fbe41a2c8191cb079ecc51e292b738a6a5e2ca`

## 15. 全部测试数量和结果

Commands:

```matlab
startup_be2
run_all_tests_be2
```

Result:

- `Running 106 BE2 tests...`
- `All BE2 tests passed.`

Round 20 tests:

- `test_BE2_pressure_error_diagnostics`
- `test_BE2_first_order_startup_state`
- `test_BE2_state_error_norms_v2`
- `test_BE2_reference_solution_strategy`
- `test_BE2_temporal_convergence_smoke_experiment_v2`
- `test_BE2_convergence_protocol_v2_no_production_runner`

## 16. 不确定问题

- Current workspace is not a git repository, so change auditing used file lists, fixture hashes, source scans, and tests rather than `git status`.
- The startup helper is a smoke startup built on existing Newton smoke machinery with duplicated initial history. It is acceptable for this convergence protocol smoke test, but it is not a final production startup strategy.
- Velocity observed order is still below two in this default short smoke case. That is reported honestly and should be investigated before any production-grade accuracy claim.

## 17. 下一轮建议

- Add a manufactured-solution or benchmark-style reference to separate startup error, projection pressure behavior, and velocity temporal order.
- Add velocity gradient or divergence-free velocity error diagnostics if velocity order remains below two.
- Experiment with slightly longer but still small-grid smoke windows to see whether velocity order approaches two away from startup transients.
- Keep pressure as a separate diagnostic unless a pressure-specific convergence theorem or acceptance target is defined.
