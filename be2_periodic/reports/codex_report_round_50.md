# Codex Round 50 报告

Round 50 的目标是把 Round 49 中真正有效的 step-local cache 从“优化原型”推进为可信的 opt-in 实验配置候选，同时对 closure/M4tensor 的真实 parfor 路径做实测，并明确不推荐 `all_safe_flags_on`。

本轮后的项目状态应表述为：

```text
周期 BE2 求解器是一个中等网格有界验证、step-cache 加速、closure 并行 benchmark 已准备好的 production-candidate workflow。
```

仍然不能表述为 fully production-validated solver。

```text
production_validated = false
pressure_diagnostic_only = true
preconditioner_deferred = true
recommended_after_cache_and_parallel_stabilize = P0 block diagonal spectral-local right preconditioner
```

## 修改文件列表

当前工作区 `/Users/haixin/Desktop/project_root` 不是 git 仓库，无法用 `git status` 或 `git diff` 精确区分“已有文件修改”和“新增文件”。按本轮实现和测试产物核对，本轮没有把优化默认开启，也没有把优化接入为新的生产 runner；核心 residual/JVP/startup/closure BFGS+Wolfe/pressure projection 数学路径不作为 Round 50 修改目标。

本轮涉及的已有运行产物/汇总文件：

- `reports/periodic_solver_round50_summary.md`
- `reports/round50_results.mat`
- `reports/round50_artifact_generation.log`
- `reports/round50_full_suite.log`

## 新增文件列表

新增文档：

- `docs/ROUND50_STEP_LOCAL_CACHE_HARDENING_PROTOCOL.md`
- `docs/REAL_CLOSURE_PARFOR_BENCHMARK_PROTOCOL.md`
- `docs/SELECTIVE_PERFORMANCE_PROFILE_POLICY.md`
- `docs/ROUND50_EFFICIENCY_COMPARISON_SPEC.md`

新增 MATLAB helper：

- `src/solver/BE2_step_local_cache_hardening_audit.m`
- `src/solver/BE2_step_local_cache_cross_grid_equivalence.m`
- `src/solver/BE2_step_local_cache_benchmark_matrix.m`
- `src/closure/BE2_closure_parfor_real_benchmark.m`
- `src/solver/BE2_make_selective_performance_profile.m`
- `src/solver/BE2_compare_selective_profile_on_off_equivalence.m`
- `src/solver/BE2_round50_efficiency_comparison.m`
- `src/solver/BE2_round50_performance_report.m`

新增测试：

- `tests/test_BE2_step_local_cache_hardening_audit.m`
- `tests/test_BE2_step_local_cache_cross_grid_equivalence.m`
- `tests/test_BE2_step_local_cache_benchmark_matrix.m`
- `tests/test_BE2_closure_parfor_real_benchmark.m`
- `tests/test_BE2_make_selective_performance_profile.m`
- `tests/test_BE2_compare_selective_profile_on_off_equivalence.m`
- `tests/test_BE2_round50_efficiency_comparison.m`
- `tests/test_BE2_round50_no_formula_change.m`

新增 Round 50 产物：

- `reports/round50/step_local_cache_hardening_audit.md`
- `reports/round50/step_local_cache_cross_grid_equivalence.md`
- `reports/round50/step_local_cache_benchmark_matrix.csv`
- `reports/round50/step_local_cache_benchmark_matrix.md`
- `reports/round50/closure_parfor_real_benchmark.csv`
- `reports/round50/closure_parfor_real_benchmark.md`
- `reports/round50/selective_performance_profile.md`
- `reports/round50/selective_profile_equivalence.md`
- `reports/round50/step_local_cache_efficiency.csv`
- `reports/round50/step_local_cache_efficiency.md`
- `reports/round50/closure_parfor_efficiency.csv`
- `reports/round50/closure_parfor_efficiency.md`
- `reports/round50/selective_profile_efficiency.md`
- `reports/round50/round50_efficiency_summary.tex`
- `reports/round50/performance_report.md`

## Step-local Cache 加固审计

正式产物：`reports/round50/step_local_cache_hardening_audit.md`

审计结论：

```text
success = 1
reason = step_local_cache_hardened
conclusion = step_local_cache_hardened
pressure_diagnostic_only = 1
production_validated = 0
```

已检查并通过的关键点：

- 相同依赖下缓存可复用。
- `qbar`、closure blocks、residual context、`qbar` derivatives、old-state derivatives 均被缓存。
- dependency hash 存在。
- `qbar`、`dt`、参数、网格、step 改变时会触发失效。
- line-search candidate 与 Newton 迭代不会误用 stale cache。

## 跨网格等价性

正式产物：`reports/round50/step_local_cache_cross_grid_equivalence.md`

比较对象为 cache off 和 cache on，pressure 只作为诊断量，不进入 primary q/v combined norm。

| grid | num_steps | q_l2 | v_l2 | combined_qv_l2 | p_zero_mean_l2 | tolerance | pass |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 3 | 9.377509920812042e-17 | 6.446868745132798e-17 | 1.137979828168753e-16 | 1.448239719132227e-14 | 1e-12 | 1 |
| 8 | 3 | 0 | 0 | 0 | 0 | 1e-12 | 1 |
| 16 | 3 | 2.537632350249741e-18 | 1.081030565868251e-17 | 1.110415626597433e-17 | 1.413904733918978e-14 | 1e-10 | 1 |

结论：

```text
reason = step_local_cache_cross_grid_equivalent
max_combined_qv_l2 = 1.137979828168753e-16
```

## Benchmark Matrix 性能矩阵

正式产物：`reports/round50/step_local_cache_benchmark_matrix.md`

该 benchmark 是 bounded MATLAB benchmark，不是 production-scale 性能保证。

| grid | repeat | baseline | cache | speedup | equivalent |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 1 | 7.224388625 | 2.199449375 | 3.284635103274427 | 1 |
| 16 | 1 | 16.35442579166667 | 2.427645625 | 6.736743461750794 | 1 |

统计：

```text
conclusion = candidate_for_recommended_opt_in_profile
speedup_mean = 5.010689282512611
speedup_std = 2.4410092296694
speedup_min = 3.284635103274427
speedup_max = 6.736743461750794
equivalence_pass_rate = 1
```

说明：全量测试内的 `test_BE2_step_local_cache_benchmark_matrix` 使用更小的 smoke 配置，日志中 `speedup_mean = 1.593193308939079`；正式 Round 50 artifact 的 benchmark matrix 使用的是上表数据。

## 真实 Closure Parfor Benchmark

正式产物：`reports/round50/closure_parfor_real_benchmark.md`

artifact generation 日志确认真实启动了 parallel pool：

```text
已连接到具有 2 个工作进程的并行池。
```

实测结果：

| grid | workers | pool | serial | parfor excl pool | speedup excl pool | rel_error | pass | row recommendation |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 8 | 2 | 1 | 0.4023470833333334 | 0.8433825416666667 | 0.4770635665972257 | 0 | 1 | long_run_only_or_experimental |
| 16 | 2 | 1 | 0.4992827916666667 | 0.822139 | 0.607297296037126 | 0 | 1 | long_run_only_or_experimental |

总体结论：

```text
parallel_pool_available = 1
reason = parallel_pool_available
recommendation = keep_experimental
```

解释：本轮确实跑到了真实 2-worker parfor，但在这些小/中等 bounded benchmark 中，parfor 排除 pool startup 后仍慢于串行 closure。因此 closure parfor 不能进入推荐 profile，只能保留为更大网格或更长运行的 experimental 选项。

全量测试内的 `test_BE2_closure_parfor_real_benchmark` 使用 `allow_pool_start=false`，因此日志中显示 `parallel_pool_unavailable`。这与正式 artifact generation 的真实 parpool benchmark 不矛盾。

## 选择性性能 Profile

正式产物：

- `reports/round50/selective_performance_profile.md`
- `reports/round50/selective_profile_equivalence.md`

本轮推荐的唯一 profile：

```text
profile.name = step_local_cache_only
profile.flags = step_local_closure_cache + step_local_derivative_cache
profile.is_default = 0
profile.is_opt_in = 1
profile.reason = step_local_cache_stable_speedup_closure_parfor_experimental
production_validated = false
pressure_diagnostic_only = true
all_safe_flags_recommended = false
```

该 profile 的等价性结果：

| grid | q_l2 | v_l2 | combined_qv_l2 | p_zero_mean_l2 | tolerance | pass |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 9.377509920812042e-17 | 6.446868745132798e-17 | 1.137979828168753e-16 | 1.448239719132227e-14 | 1e-12 | 1 |
| 8 | 0 | 0 | 0 | 0 | 1e-12 | 1 |
| 16 | 2.537632350249741e-18 | 1.081030565868251e-17 | 1.110415626597433e-17 | 1.413904733918978e-14 | 1e-10 | 1 |

## 优化前后效率展示

正式产物：

- `reports/round50/step_local_cache_efficiency.md`
- `reports/round50/closure_parfor_efficiency.md`
- `reports/round50/selective_profile_efficiency.md`
- `reports/round50/round50_efficiency_summary.tex`

必须保留的边界声明：

```text
All runtime comparisons are bounded MATLAB benchmark results, not production-scale performance guarantees.
```

step-local cache 的 before/after：

| optimization_case | grid | pass_rate | runtime_before | runtime_after | speedup_mean | recommendation |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| step_local_cache_only | 8 | 1 | 7.224388625 | 2.199449375 | 3.284635103274427 | recommend_opt_in |
| step_local_cache_only | 16 | 1 | 16.35442579166667 | 2.427645625 | 6.736743461750794 | recommend_opt_in |

closure parfor 的 before/after：

| optimization_case | grid | pass_rate | runtime_before | runtime_after | speedup_mean | recommendation |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| closure_parfor_workers_2 | 8 | 1 | 0.4023470833333334 | 0.8433825416666667 | 0.4770635665972257 | keep_experimental |
| closure_parfor_workers_2 | 16 | 1 | 0.4992827916666667 | 0.822139 | 0.607297296037126 | keep_experimental |

## 推荐优化

只推荐一个 opt-in experimental profile：

```text
step_local_cache_only
```

包含 flags：

```text
step_local_closure_cache
step_local_derivative_cache
```

推荐理由：

- 跨网格 q/v 等价性通过。
- 正式 bounded benchmark 中 `speedup_mean = 5.010689282512611`。
- 不改变 residual/JVP/startup/closure/pressure 的数学公式。
- 不默认开启，只能显式 opt-in。

## 保持 Experimental 的优化

以下优化不进入 recommended profile：

- `closure_parfor_only`
- `newton_local_jvp_cache_only`
- `pointwise_block_jvp_only`
- `gmres_shape_buffers_only`
- `combined_safe_flags`

原因：

- `closure_parfor_only` 本轮真实 parpool benchmark 可运行，但 2-worker 小/中等 bounded case 变慢。
- `newton_local_jvp_cache_only`、`pointwise_block_jvp_only`、`gmres_shape_buffers_only` 在 Round 49 benchmark 中没有稳定正收益，或 split 仍过于 partial。
- `combined_safe_flags` 混合了有正收益和无正收益/负收益的 flag，不能因为表面总速度而推荐。
- 本轮明确不推荐 `all_safe_flags_on`。

## 预处理器延后

本轮继续不实现 production preconditioner。

```text
preconditioner_deferred = true
recommended_after_cache_and_parallel_stabilize = P0 block diagonal spectral-local right preconditioner
```

理由：

- 先稳定 step-local cache 的依赖和失效机制。
- 先用真实 parfor benchmark 判断 closure/M4tensor 并行是否有实际收益。
- 之后再判断 GMRES iteration reduction 是否仍是主要瓶颈。
- 现在实现 P0 preconditioner 会扩大行为面，不符合本轮“筛选并巩固已有有效优化”的目标。

## Pressure 仅诊断确认

本轮继续保持：

```text
pressure_diagnostic_only = true
```

所有 primary profile/equivalence 判断只使用 q/v combined norm；pressure 只作为诊断量报告，不进入 primary acceptance norm。

## 无公式改动审计

全量测试日志中 `test_BE2_round50_no_formula_change` 通过：

```text
default_off = 1
forbidden_hit_count = 0
profile_name = step_local_cache_only
pressure_diagnostic_only = 1
```

本轮未引入：

- finite-difference production matvec；
- residual-differencing matvec；
- Dirichlet/LGL 二阶路径；
- production preconditioner；
- 默认开启的优化；
- pressure 进入 primary q/v norm；
- fully production-validated 声明。

Round 36 到 Round 49 的 no-formula-change 守卫在本次全量测试中也继续通过，closure BFGS+Wolfe、startup residual/JVP、二阶 residual/JVP 的守卫未报错。

## 禁止文件/路径状态

全量测试中的 Round 50 守卫给出：

```text
forbidden_hit_count = 0
```

本轮没有新增生产 runner，没有触碰 Dirichlet/LGL 二阶路径，也没有把 `../matlab` 原始 MATLAB 工程纳入修改目标。由于当前目录无 git 元数据，这里不能用 git diff 形式给出 forbidden path 的文件级修改证明；以 Round 50 守卫测试和全量 suite 输出作为本轮证据。

## 测试结果

已完成验证：

```text
CHECKCODE_TOTAL = 0
```

该 `checkcode` 覆盖 Round 50 新增的 8 个 MATLAB helper 和 8 个测试文件。

全量测试命令使用 MATLAB R2025b 运行：

```text
startup_be2
run_all_tests_be2
```

全量测试结果：

```text
All BE2 tests passed.
TEST_COUNT = 312
FAILURE_COUNT = 0
```

对应日志：

- `reports/round50_full_suite.log`

artifact generation 结果：

```text
ROUND50_AUDIT = step_local_cache_hardened
ROUND50_EQGRID = step_local_cache_cross_grid_equivalent
ROUND50_CACHE_SPEEDUP_MEAN = 5.010689282512611
ROUND50_PARFOR = keep_experimental
ROUND50_PROFILE = step_local_cache_only
```

对应日志：

- `reports/round50_artifact_generation.log`

## 不确定问题

- `n = 32` 没有进入本轮正式自动 benchmark 表；当前结论只覆盖本轮已跑的 bounded grid 数据。
- closure parfor 在 2-worker、grid 8/16 下慢于串行；更大网格、更长时间窗或不同 worker 数是否有收益仍未确定。
- velocity temporal order 相关历史诊断仍显示 `velocity_below_second_order_reference_limited` 或 `velocity_below_second_order_unresolved`；这不是 Round 50 性能筛选直接引入的问题，但仍不应写成生产级二阶验证完成。
- 当前项目仍是 production-candidate，不是 fully production-validated。

## 下一轮建议

1. 若要继续性能线，优先在更大网格或更长运行上手动扩展 step-local cache benchmark，尤其补 `n = 32` 或更接近实际目标的 case。
2. closure/M4tensor parfor 只在更大问题规模上继续测试；不要在当前数据下推荐默认或常规开启。
3. 若 step-local cache 和 closure 并行边界都稳定，再回到 P0 block diagonal spectral-local right preconditioner 的设计验证。
4. 继续保持 pressure diagnostic-only，不把 pressure error 混入 primary q/v combined norm。
5. 所有性能优化继续保持 default-off；推荐配置只允许显式 opt-in。
