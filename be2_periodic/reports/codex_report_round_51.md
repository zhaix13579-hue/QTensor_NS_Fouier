# Codex Round 51 报告

Round 51 的目标是围绕当前 periodic BE2 production-candidate workflow 的真实计算瓶颈做三项工作：

1. closure / M4tensor 的严格逐点 `parfor` 原型，并在接近实际目标的 `32x32` Fourier grid 上 benchmark；
2. expanded pointwise tensor block JVP，把已确认纯局部的 analytic JVP 项移动到 pointwise storage + pointwise apply；
3. 在前两项通过等价性后，构造 default-off 的 P0 spectral-local 右预条件器 smoke 原型。

本轮后的状态应表述为：

```text
周期 BE2 求解器是一个中等网格有界、closure 并行已测试、pointwise JVP 已安全扩展、P0 预条件器已有负结果 smoke 原型的 production-candidate workflow。
```

仍然不能表述为 fully production-validated solver。

```text
production_validated = false
pressure_diagnostic_only = true
no_formula_changes = true
finite_difference_production_jvp = false
residual_differencing_matvec = false
default_on_round51_optimizations = false
```

## 修改文件列表

当前工作区 `/Users/haixin/Desktop/project_root/be2_periodic` 不是 git 仓库，无法用 `git status` 或 `git diff` 精确区分“已有文件修改”和“新增文件”。按本轮实现与静态检查可确认，已有配置入口中加入了 Round 51 的 default-off 选项，但没有把优化默认打开。

可确认涉及的已有入口文件：

- `src/config/BE2_default_options.m`
- `src/solver/BE2_make_periodic_solver_options.m`

可确认更新/生成的汇总产物：

- `reports/periodic_solver_round51_summary.md`
- `reports/round51_results.mat`
- `reports/round51_artifact_generation.log`
- `reports/round51_artifact_refresh.log`
- `reports/round51_full_suite.log`

## 新增文件列表

新增文档：

- `docs/ROUND51_CLOSURE_PARFOR_N32_PROTOCOL.md`
- `docs/CLOSURE_PARFOR_WORKER_AND_POOL_POLICY.md`
- `docs/CLOSURE_PARFOR_EQUIVALENCE_AND_BENCHMARK_SPEC.md`
- `docs/ROUND51_POINTWISE_JVP_EXPANSION_PROTOCOL.md`
- `docs/POINTWISE_BLOCK_DEPENDENCY_AND_INVALIDATION_POLICY.md`
- `docs/MATRIX_FREE_FFT_PLUS_POINTWISE_BLOCK_JVP_SPEC.md`
- `docs/ROUND51_CLOSURE_PARFOR_POINTWISE_JVP_PRECONDITIONER_PROTOCOL.md`
- `docs/P0_SPECTRAL_LOCAL_PRECONDITIONER_SPEC.md`
- `docs/RIGHT_PRECONDITIONED_GMRES_POLICY.md`
- `docs/PRECONDITIONER_DOES_NOT_REPLACE_JVP_POLICY.md`

新增 MATLAB helper：

- `src/closure/BE2_closure_parfor_pool_manager.m`
- `src/closure/BE2_closure_solve_from_q_parfor_strict.m`
- `src/closure/BE2_closure_parfor_n32_benchmark.m`
- `src/closure/BE2_closure_parallel_speedup_report.m`
- `src/jvp/BE2_classify_jvp_terms_pointwise_spectral_mixed.m`
- `src/jvp/BE2_build_pointwise_tensor_blocks_expanded_periodic.m`
- `src/jvp/BE2_apply_pointwise_tensor_blocks_expanded_periodic.m`
- `src/jvp/BE2_jvp_expanded_pointwise_equivalence_audit.m`
- `src/jvp/BE2_pointwise_jvp_memory_time_report.m`
- `src/preconditioner/BE2_make_P0_spectral_local_preconditioner.m`
- `src/preconditioner/BE2_apply_P0_spectral_local_preconditioner.m`
- `src/preconditioner/BE2_gmres_with_P0_preconditioner_smoke.m`
- `src/preconditioner/BE2_compare_preconditioned_unpreconditioned_gmres.m`
- `src/preconditioner/BE2_preconditioner_round51_report.m`
- `src/solver/BE2_round51_efficiency_and_solver_display.m`
- `src/solver/BE2_round51_performance_report.m`

新增测试：

- `tests/test_BE2_closure_parfor_pool_manager.m`
- `tests/test_BE2_closure_solve_from_q_parfor_strict.m`
- `tests/test_BE2_closure_parfor_n32_benchmark.m`
- `tests/test_BE2_classify_jvp_terms_pointwise_spectral_mixed.m`
- `tests/test_BE2_build_pointwise_tensor_blocks_expanded_periodic.m`
- `tests/test_BE2_apply_pointwise_tensor_blocks_expanded_periodic.m`
- `tests/test_BE2_jvp_expanded_pointwise_equivalence_audit.m`
- `tests/test_BE2_make_P0_spectral_local_preconditioner.m`
- `tests/test_BE2_apply_P0_spectral_local_preconditioner.m`
- `tests/test_BE2_gmres_with_P0_preconditioner_smoke.m`
- `tests/test_BE2_compare_preconditioned_unpreconditioned_gmres.m`
- `tests/test_BE2_round51_no_formula_change.m`

新增 Round 51 产物：

- `reports/round51/closure_parfor_n32_benchmark.md`
- `reports/round51/closure_parfor_n32_benchmark.csv`
- `reports/round51/closure_parfor_n32_efficiency.md`
- `reports/round51/closure_parfor_n32_efficiency.csv`
- `reports/round51/closure_parallel_speedup_report.md`
- `reports/round51/pointwise_jvp_efficiency.md`
- `reports/round51/pointwise_jvp_efficiency.csv`
- `reports/round51/P0_preconditioner_smoke.md`
- `reports/round51/P0_preconditioner_efficiency.md`
- `reports/round51/P0_preconditioner_efficiency.csv`
- `reports/round51/round51_efficiency_summary.tex`
- `reports/round51/performance_report.md`
- `reports/codex_report_round_51.md`

## closure/M4tensor parfor implementation

正式实现路径：

```text
BE2_closure_solve_from_q_parfor_strict
-> BE2_closure_single_Qmat
-> M4tensor_Q
-> BE2_closure_bfgs_linesearch_solver
-> BE2_closure_line_search_wolfe
```

本轮只改变空间格点之间的调度方式。每个 grid point 仍独立调用原 single-point closure stack，保留原 `M4tensor_Q`、BFGS update、Wolfe LineSearch、closure tolerance、admissibility/projection handling 和 failure handling。实现中记录：

- `strict_parfor = true`
- `no_cross_point_warm_start = true`
- `no_mutable_shared_state = true`
- `backend_used = serial | parfor`
- worker count、pool startup time、excluding/including pool startup time

默认行为保持关闭：

```text
use_closure_parfor = false
closure_parfor_start_pool_if_missing = false
```

## n≈32 closure parfor benchmark

正式产物：

- `reports/round51/closure_parfor_n32_benchmark.md`
- `reports/round51/closure_parfor_n32_benchmark.csv`
- `reports/round51/closure_parallel_speedup_report.md`

重要接口说明：

```text
物理目标 n=31 对应代码接口 Nx=Ny=32，即 32x32 Fourier grid。
```

artifact generation 日志确认正式启动过 2-worker 和 4-worker pool：

```text
已连接到具有 2 个工作进程的并行池。
已连接到具有 4 个工作进程的并行池。
```

实测结果：

| grid | workers | serial | parfor excl pool | speedup excl pool | rel_error | pass | row recommendation |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 16 | 2 | 1.047630833333333 | 1.568842916666666 | 0.6677729313775043 | 0 | 1 | keep_experimental_overhead_dominant |
| 32 | 2 | 1.749324916666667 | 1.06992125 | 1.635003432885053 | 0 | 1 | recommend_for_medium_large_opt_in |
| 16 | 4 | 0.5230629583333334 | 2.462313416666667 | 0.2124274492405702 | 0 | 1 | keep_experimental_overhead_dominant |
| 32 | 4 | 1.797853 | 1.450454916666667 | 1.239509742317051 | 0 | 1 | recommend_for_medium_large_opt_in |

总体结论：

```text
recommendation = recommend_for_medium_large_opt_in
reason = parfor_backend_completed
max_speedup_excluding_pool = 1.635003432885053
equivalence_pass_rate = 1
```

解释：`16x16` 上 parfor 仍明显受调度开销影响，不能推荐；`32x32` 上 2-worker 和 4-worker 都快于 serial，其中 2-worker 更好。因此 closure parfor 可以作为中大网格显式 opt-in 选项，但不应 default-on，也不能作为 production-scale 性能保证。

## closure serial vs parfor equivalence

等价性随 benchmark 同步检查。所有正式行均满足：

```text
closure_rel_error = 0
M_l2 = 0
M_inv_l2 = 0
m4P_l2 = 0
B_l2 = 0
failure_count_serial = 0
failure_count_parallel = 0
equivalence_pass = 1
```

这说明 strict parfor 路径在这些有界测试中没有改变 closure 数值结果，只改变了格点调度。

## expanded pointwise tensor block JVP

正式实现：

- `src/jvp/BE2_classify_jvp_terms_pointwise_spectral_mixed.m`
- `src/jvp/BE2_build_pointwise_tensor_blocks_expanded_periodic.m`
- `src/jvp/BE2_apply_pointwise_tensor_blocks_expanded_periodic.m`

本轮移动到 pointwise block 的项：

- Q residual 的 `dq_new` mass block；
- momentum residual 的 `rho_s * dv_tilde_new` mass block。

本轮保留在原 matrix-free analytic path 的项：

- FFT derivative terms；
- pressure/projection terms；
- advection derivatives；
- `div_N_mu`；
- `div_kappaM4`；
- `gradQ_dot_mu`；
- Q residual 中的 `M * DIplus(q_new,q_cur)[dq]`。

关键决定：默认不把 `M*DIplus` 移到 pointwise block，因为当前 `BE2_Dmu_plus_jvp` / `BE2_jvp_Iplus_periodic` 路径含谱导数，不是纯局部 pointwise 项。代码中只有显式设置 `allow_round51_M_DIplus_pointwise` 且提供对应 `q_cur` 时才进入实验分支；默认路径保留原 analytic matrix-free 计算。

## original JVP vs pointwise JVP equivalence

正式 audit 结论：

```text
jaudit.success = 1
jvp_rel_error = 0
split_completeness = partial
uses_global_sparse = 0
uses_finite_difference_jvp = 0
pressure_diagnostic_only = true
production_validated = false
```

解释：本轮 pointwise JVP 是 safe partial split，不是完整 JVP 替换。等价性结论只针对已移动的局部子路径和完整 analytic matrix-free 路径组合后的结果。

## matrix-free JVP confirmation

本轮没有新增 production finite-difference JVP，也没有新增 residual-differencing matvec。GMRES/JVP 的主 operator 仍使用 exact analytic JVP；expanded pointwise blocks 只承担已确认局部的 analytic 子项。

确认项：

```text
uses_global_sparse = 0
uses_finite_difference_jvp = 0
finite_difference_production_jvp = false
residual_differencing_matvec = false
```

## P0 spectral-local preconditioner design

正式实现：

- `src/preconditioner/BE2_make_P0_spectral_local_preconditioner.m`
- `src/preconditioner/BE2_apply_P0_spectral_local_preconditioner.m`

设计边界：

```text
P0^{-1} ≈ diag(P_Q^{-1}, P_v^{-1})
```

Q block 使用 Fourier Helmholtz-like inverse：

```text
(alpha_Q + dt * gamma_Q * |k|^2)^(-1)
```

velocity block 使用 projection-aware spectral inverse：

```text
project_k(r_v) / (rho_s + dt * eta * |k|^2)
```

必须保留的限制：

- P0 是 approximate right preconditioner；
- P0 default-off；
- P0 不替代 exact analytic JVP；
- GMRES operator 仍是原 exact analytic JVP；
- zero mode 单独处理；
- 当前 smoke 不通过，因此不推荐使用。

## P0 right-preconditioned GMRES smoke

正式产物：

- `reports/round51/P0_preconditioner_smoke.md`

实测结论：

```text
success = 0
reason = P0_not_equivalent_enough_for_smoke
gmres_iterations_without_prec = 4
gmres_iterations_with_prec = 13
linear_residual_without_prec = 6.088223401409956e-13
linear_residual_with_prec = 2.779945959017298e-04
newton_residual_after_step_without_prec = 1.508771746303524e-10
newton_residual_after_step_with_prec = 2.779947829611086e-04
runtime_without_prec = 0.2894757916666666
runtime_with_prec = 0.6496118749999999
preconditioner_replaces_jvp = 0
```

结论：P0 smoke 当前是不合格的负结果。它没有减少 GMRES 迭代数，反而从 4 增加到 13；linear residual 与 Newton step 后 residual 也明显更差。因此 P0 不能进入推荐 profile，也不能声称 promising。

## unpreconditioned vs preconditioned GMRES comparison

正式产物：

- `reports/round51/P0_preconditioner_efficiency.md`
- `reports/round51/P0_preconditioner_efficiency.csv`

对比表：

| case | runtime before | runtime after | speedup | iter before | iter after | pass | reason |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| P0_right_preconditioned_GMRES | 0.2894757916666666 | 0.6496118749999999 | 0.445613454444112 | 4 | 13 | 0 | P0_not_equivalent_enough_for_smoke |

解释：`speedup < 1`，且 `pass = 0`。这不是性能优化结果，而是一个明确的 smoke 负结果，用于指导下一轮重新设计或推迟预条件器。

## efficiency display

正式效率产物：

- `reports/round51/closure_parfor_n32_efficiency.md`
- `reports/round51/pointwise_jvp_efficiency.md`
- `reports/round51/P0_preconditioner_efficiency.md`
- `reports/round51/round51_efficiency_summary.tex`

所有效率展示均保留边界声明：

```text
All runtime comparisons are bounded MATLAB benchmark results, not production-scale performance guarantees.
```

closure parfor：

- `32x32, 2 workers`: speedup `1.635003432885053`
- `32x32, 4 workers`: speedup `1.239509742317051`
- `16x16` 两个 worker 设置都慢于 serial

expanded pointwise JVP：

```text
runtime_before = 0.1412879305555556
runtime_after = 0.1359425694444444
speedup = 1.039320730312484
pass = 1
recommendation = safe_partial_pointwise_subpath
reason = partial_full_path_timing_not_production_speedup
```

该 `1.0393x` 是保守 full path timing，不是局部 block apply 的夸大加速。局部 apply 时间只作为诊断，不作为完整 JVP 加速声明。

P0：

```text
speedup = 0.445613454444112
pass = 0
recommendation = P0_not_equivalent_enough_for_smoke
```

## pressure diagnostic-only confirmation

本轮所有报告和 helper 仍保持：

```text
pressure_diagnostic_only = true
production_validated = false
```

pressure 只作为 diagnostic quantity，不进入 primary q/v combined norm，也不作为本轮优化推荐的主判断依据。

## no-formula-change audit

静态测试：

- `tests/test_BE2_round51_no_formula_change.m`

审计覆盖：

- Round 51 optimization flags default-off；
- P0 不替代 exact JVP；
- Round 51 新增核心文件中不含 `finite-difference`、`residual-differencing`、`trust-region`、`fminunc`、`../matlab` 等禁止模式；
- `production_validated = false`；
- `pressure_diagnostic_only = true`。

重新运行的 MATLAB `checkcode` 汇总：

```text
CHECKCODE_TOTAL = 0
```

## 是否修改禁止文件

未修改 `../matlab` 原始 MATLAB 工程，未处理 Dirichlet/LGL 二阶版本，未把 closure BFGS + Wolfe LineSearch 改成其他优化器，未降低 tolerance，未把 parfor / expanded pointwise JVP / P0 preconditioner 默认开启。

本轮禁止项状态：

```text
no formula changes = true
no tolerance loosening = true
no finite-difference production JVP = true
no residual-differencing matvec = true
no change to closure BFGS + Wolfe LineSearch = true
no default-on Round 51 optimization = true
pressure remains diagnostic-only = true
production_validated = false
```

## 全部测试数量和结果

全量测试日志：

- `reports/round51_full_suite.log`

结果：

```text
All BE2 tests passed.
TEST_COUNT = 324
FAILURE_COUNT = 0
```

静态检查：

```text
CHECKCODE_TOTAL = 0
```

## 不确定问题

1. closure parfor 的正式 benchmark 只有 bounded MATLAB benchmark 与单次 repeat；`32x32` 已显示有意义加速，但还不能代表 production-scale 长运行。
2. `16x16` 上 parfor 明显慢于 serial，说明调度开销仍是小网格瓶颈；应避免小网格默认启用。
3. expanded pointwise JVP 目前是 partial split。`M*DIplus` 默认不移动，原因是当前 DIplus 路径含谱导数；若未来要移动，需要先重构并证明该项的局部化条件。
4. P0 当前 smoke 是负结果。它不是“需要调参即可推荐”的状态，而是需要重新审查预条件器数学近似、scaling、变量块耦合和 right-preconditioned operator 包装。
5. 当前仍是 production-candidate workflow，不是 fully production-validated solver。

## 下一轮建议

1. 对 closure parfor 做更稳定的 medium/large 网格 benchmark：至少增加 repeat、固定 pool lifecycle，并比较 2/4 workers 在 `32x32` 以上的收益。
2. 继续把 closure/M4tensor 作为主要优化对象，优先分析单点 BFGS/LineSearch 迭代分布、failure diagnostics、以及是否存在安全的 per-point 初始化改进；不要先改公式。
3. 对 expanded pointwise JVP 只继续推进可严格证明为局部 analytic 的项；`M*DIplus` 在谱导数依赖没有拆清前继续留在原 matrix-free path。
4. P0 当前不推荐。下一轮若继续做预条件器，应先从失败 residual 和变量块 scaling 入手，重新设计 smoke 验收标准；在通过等价性前不得接入生产路径。
5. 后续正式报告继续使用中文，并保留 `production_validated = false` 与 `pressure_diagnostic_only = true` 的显式声明。
