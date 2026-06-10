# Round 51 性能与求解器原型报告

本轮围绕 closure/M4tensor 并行、expanded pointwise JVP 和 P0 右预条件 GMRES smoke 展开。所有优化仍为 default-off 或显式 benchmark/smoke 路径。

- `production_validated`: false
- `pressure_diagnostic_only`: true
- `interface_note`: 物理目标 n=31 对应代码接口 Nx=Ny=32，即 32x32 Fourier grid。

## closure/M4tensor parfor

- `recommendation`: recommend_for_medium_large_opt_in
- `reason`: parfor_backend_completed
- `parallel_pool_available`: 1
- `max_speedup_excluding_pool`: 1.635003432885053

## expanded pointwise JVP

- `success`: 1
- `jvp_rel_error`: 0
- `split_completeness`: partial
- `uses_global_sparse`: 0
- `uses_finite_difference_jvp`: 0
- `pointwise_apply_time_mean`: 0.001801208333333333

- `expanded_full_path_time_mean`: 0.1359425694444444

## P0 右预条件 GMRES smoke

- `success`: 0
- `reason`: P0_not_equivalent_enough_for_smoke
- `gmres_iterations_without_prec`: 4
- `gmres_iterations_with_prec`: 13
- `preconditioner_replaces_jvp`: 0

## 效率展示

All runtime comparisons are bounded MATLAB benchmark results, not production-scale performance guarantees.

- `closure_parfor_n32_efficiency`: reports/round51/closure_parfor_n32_efficiency.md
- `pointwise_jvp_efficiency`: reports/round51/pointwise_jvp_efficiency.md
- `P0_preconditioner_efficiency`: reports/round51/P0_preconditioner_efficiency.md
- `round51_efficiency_summary_tex`: reports/round51/round51_efficiency_summary.tex
