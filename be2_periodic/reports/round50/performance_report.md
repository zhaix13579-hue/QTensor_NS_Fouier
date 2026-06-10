# Round 50 性能巩固报告

本轮目标是把 Round 49 中真正有效的 step-local cache 从原型推进为可信的 opt-in 实验配置候选，同时真实检查 closure parfor 环境是否可用。

当前状态：周期 BE2 求解器是一个中等网格有界验证、step-cache 加速、closure 并行 benchmark 已准备好的 production-candidate workflow。

- `production_validated`: false
- `pressure_diagnostic_only`: true
- `preconditioner_deferred`: true
- `recommended_after_cache_and_parallel_stabilize`: P0 block diagonal spectral-local right preconditioner

## Step-local cache 加固

- `success`: 1
- `reason`: step_local_cache_hardened
- `conclusion`: step_local_cache_hardened
- `cache_reuse_same_dependency`: 1
- `invalidate_on_qbar_change`: 1
- `invalidate_on_dt_change`: 1
- `invalidate_on_param_change`: 1
- `invalidate_on_grid_change`: 1

## 跨网格等价性

- `reason`: step_local_cache_cross_grid_equivalent
- `success`: 1
- `max_combined_qv_l2`: 1.137979828168753e-16

## Step-local cache benchmark matrix

- `conclusion`: candidate_for_recommended_opt_in_profile
- `speedup_mean`: 5.010689282512611
- `speedup_std`: 2.4410092296694
- `speedup_min`: 3.284635103274427
- `speedup_max`: 6.736743461750794
- `equivalence_pass_rate`: 1

## Closure parfor 真实 benchmark

- `recommendation`: keep_experimental
- `reason`: parallel_pool_available
- `parallel_pool_available`: 1

## 选择性 profile

- `profile_name`: step_local_cache_only
- `profile_flags`: step_local_closure_cache+step_local_derivative_cache
- `profile_is_default`: 0
- `profile_is_opt_in`: 1
- `profile_equivalence_success`: 1
- `all_safe_flags_recommended`: false

## 效率展示

All runtime comparisons are bounded MATLAB benchmark results, not production-scale performance guarantees.

- `step_local_cache_efficiency`: reports/round50/step_local_cache_efficiency.md
- `closure_parfor_efficiency`: reports/round50/closure_parfor_efficiency.md
- `selective_profile_efficiency`: reports/round50/selective_profile_efficiency.md
- `round50_efficiency_summary_tex`: reports/round50/round50_efficiency_summary.tex

## 保持 experimental 的优化

- `newton_local_jvp_cache_only`
- `pointwise_block_jvp_only`
- `gmres_shape_buffers_only`
- `combined_safe_flags`

这些优化在 Round 49 benchmark 中没有显示稳定正收益，或当前 split 过于 partial，本轮不纳入推荐 profile。
