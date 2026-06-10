# Round 19 Codex Report

## 1. 修改文件列表

- `be2_periodic/src/diagnostics/BE2_check_smoke_production_boundary.m`

修改原因：允许文件名带 `short`、`smoke` 或 `experiment` 的短时间实验 helper 被分类为 smoke/experiment helper，同时继续禁止 production trajectory runner 名称。

未修改 residual formulas、analytic JVP formulas、existing fixtures 或 `../matlab/`。

## 2. 新增文件列表

文档：

- `be2_periodic/docs/TEMPORAL_CONVERGENCE_EXPERIMENT_SPEC.md`

实验 helper：

- `be2_periodic/src/experiments/BE2_make_convergence_initial_state.m`
- `be2_periodic/src/experiments/BE2_run_short_newton_smoke_trajectory.m`
- `be2_periodic/src/experiments/BE2_compute_state_error_norms.m`
- `be2_periodic/src/experiments/BE2_estimate_temporal_order.m`
- `be2_periodic/src/experiments/BE2_temporal_convergence_smoke_experiment.m`
- `be2_periodic/src/experiments/BE2_convergence_report_summary.m`

测试：

- `be2_periodic/tests/test_BE2_convergence_initial_state.m`
- `be2_periodic/tests/test_BE2_state_error_norms.m`
- `be2_periodic/tests/test_BE2_estimate_temporal_order.m`
- `be2_periodic/tests/test_BE2_temporal_convergence_smoke_experiment.m`
- `be2_periodic/tests/test_BE2_temporal_convergence_no_production_runner.m`

## 3. Convergence Initial State 说明

`BE2_make_convergence_initial_state(ops, params, opts)` 构造 deterministic smooth periodic state：

- `q_prev`
- `q_cur`
- `v_prev`
- `v_cur`
- `p_cur`
- `t_cur`
- `step`

第一版使用相同的 previous/current q 和 v 作为保守二阶启动 smoke state。压力去均值，q 保持 admissible 且远离物理边界。

测试诊断：

- q min lambda: `-0.02288738520843529`
- q max lambda: `0.01978766650534866`
- q distance to lower: `0.310445948124898`
- q distance to upper: `0.6468790001613179`
- pressure mean: `1.301042606982605e-18`
- derivative norm: `0.01727862186635045`
- divergence norm: `0.2566257748048492`

## 4. Short Newton Smoke Trajectory 说明

`BE2_run_short_newton_smoke_trajectory` 是 short/smoke/experiment helper，不是 production trajectory runner。

它只用于小网格短时间 convergence smoke experiment，内部每步调用：

```matlab
BE2_step2_newton_smoke(...)
```

每步记录轻量诊断：

- residual reduction ratio；
- q admissibility；
- q min/max eigenvalue；
- q distance to physical bounds；
- divergence after projection；
- pressure mean；
- solver reason；
- step accepted flag。

它不保存 closure blocks，不做大规模 I/O，不实现 production trajectory API。

## 5. dt_list 和 T

默认 smoke experiment：

- `Nx = Ny = 4`
- `T = 2.0e-5`
- `dt_list = [1.0e-5, 5.0e-6, 2.5e-6]`

步数分别为：

- `dt = 1.0e-5`: 2 steps
- `dt = 5.0e-6`: 4 steps
- `dt = 2.5e-6`: 8 steps

最细 `dt = 2.5e-6` 的结果作为 reference。

## 6. q/v/p Error Norms

误差以最细时间步结果为 reference。Pressure 比较前去均值。

L2 errors:

- `q_l2 = [9.814428043802839e-12, 2.187505300763883e-12]`
- `v_l2 = [1.559690580355303e-08, 5.221733138555139e-09]`
- `p_l2 = [42129.09202997662, 28086.061353325]`
- `combined_l2 = [42129.09202997662, 28086.061353325]`

说明：pressure error 当前主导 combined norm。这是 smoke diagnostic 的观察结果，不解释为最终 production convergence 结论。

## 7. Observed Temporal Orders

Observed order from `[dt, dt/2]` errors:

- q L2 order: `2.1656176812000134`
- v L2 order: `1.5786592136225890`
- p L2 order: `0.5849625007207837`
- combined L2 order: `0.5849625007207837`
- order estimate valid flag: `true`

这些数值只说明当前短时间 smoke framework 能产生有限、可重复的 observed-order diagnostics。由于 pressure/combined order 明显不是 2，本轮不声称完成 production-grade 二阶时间精度验证。

## 8. 是否 Informative

`BE2_temporal_convergence_smoke_experiment` 标记：

- `is_informative = true`
- `errors_monotone = true`
- notes: `informative smoke convergence diagnostics; not a production accuracy claim`

这里的 informative 仅表示短时间 smoke 误差有限且随 dt 减小，并不表示最终二阶收敛验证已经完成。

## 9. q Admissibility 与 q Margin

所有短时间 smoke runs 完成且 q 保持 admissible。

Summary diagnostics:

- min q distance to lower bound: `0.31044646290732025`
- no q boundary warning triggered in this smooth case
- max residual reduction ratio across steps: `6.4845193602703721e-08`

## 10. Projection Divergence Diagnostics

Projection diagnostics:

- max divergence after projection: `8.9635270906746585e-09`

测试阈值要求 projection 后 divergence 小于 `1.0e-6`，已通过。

## 11. No-Production-Runner Audit

Round 19 审计结果：

- short smoke trajectory helper count: `1`
- production stepper file count: `0`
- production solver file count: `0`
- production trajectory runner file count: `0`
- forbidden matvec hit count: `0`
- Dirichlet/LGL second-order file count: `0`
- Legendre/LGL derivative hit count: `0`
- legacy recent file count: `0`

`BE2_check_smoke_production_boundary` result:

- `passed = true`
- `has_production_stepper = false`
- `has_production_solver = false`
- `has_trajectory_runner = false`
- `has_forbidden_matvec = false`
- `calls_legendre_lgl_derivatives = false`

## 12. 是否修改禁止文件

否。

本轮没有修改：

- Round 04/05/06 residual formulas；
- Round 10/11 analytic JVP formulas；
- existing fixtures；
- `../matlab/`；
- q/v shape convention；
- coupled unknown packing order。

本轮没有新增：

- production trajectory runner；
- production stepper；
- production Newton-GMRES solver；
- long-run simulation；
- Dirichlet/LGL second-order path。

Fixture hash 审计显示已有 fixtures 未变化：

- `BE2_coupled_directional_audit_case_v1.mat`: `80bb3e6973f7d11d833592a7049abcaa0d72145db6e3c0f3174eeff61a0055a7`
- `BE2_newton_projection_stress_diagnostics_case_v1.mat`: `320ef92c04d982360af68d376b740d413a0e572ce0afe594b46a539b9564b457`
- `BE2_newton_smoke_diagnostics_case_v1.mat`: `de422ab9e40896ff91b0d568c8faf1beafa26567a3de9bbd3ecc2ee47f7cf451`
- `BE2_newton_step_summary_case_v1.mat`: `a07f7694633b8d60bdbc37c5f58896ad888bfa950650cbcc30465fbaac0a1ea6`
- `BE2_picard_newton_step_comparison_case_v1.mat`: `f2dece4dee4f6abf4e71486160f962ad39330861888ffe4fa6eae371f799d687`
- `BE2_picard_smoke_diagnostics_case_v1.mat`: `a305d560778ffb0a7ea2e81abec6491e212c601b88e60c52dbfaa84058b0e3df`
- `BE2_residual_projection_stress_case_v1.mat`: `76f416e2b720c9ef1c518a6abb2b06823ec35c1411245c4d8e268a30d26ac8ad`
- `BE2_residual_regression_case_v1.mat`: `ced39508124b5528a059ec7e68fbe41a2c8191cb079ecc51e292b738a6a5e2ca`

## 13. 全部测试数量和结果

运行命令：

```matlab
startup_be2
run_all_tests_be2
```

结果：

- `Running 100 BE2 tests...`
- `All BE2 tests passed.`

Round 19 新增测试：

- `test_BE2_convergence_initial_state`
- `test_BE2_state_error_norms`
- `test_BE2_estimate_temporal_order`
- `test_BE2_temporal_convergence_smoke_experiment`
- `test_BE2_temporal_convergence_no_production_runner`

## 14. 不确定问题

- 当前 workspace 不是 git repository，因此无法用 `git status` 列出变更；本报告使用文件清单、fixture hash、源码扫描和测试结果替代。
- 当前 convergence smoke experiment 的 pressure/combined observed order 约为 `0.585`，不是二阶。它说明框架能运行并产生诚实诊断，但还不能作为二阶时间精度验证。
- `q_prev == q_cur`、`v_prev == v_cur` 是第一版 conservative startup；未来 production convergence study 可能需要更一致的二阶启动策略或 manufactured/reference solution。

## 15. 下一轮建议

- 定义 manufactured smooth reference 或更可靠的 reference generation strategy。
- 分离 pressure error 的诊断尺度，避免 pressure gauge/projection scaling 主导 combined norm。
- 增加多个 deterministic smooth convergence cases，但仍保持小网格短时间。
- 在允许 production stepper 前，先冻结 convergence experiment 的验收协议和 reporting schema。
