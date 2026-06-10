# Codex Report Round 03

## 1. 修改文件列表

- `be2_periodic/src/config/BE2_default_options.m`
  - 新增 `closure_diagnostics=false`
  - 新增 `closure_fail_on_error=true`

## 2. 新增文件列表

- `be2_periodic/docs/SHAPE_CONVENTIONS.md`
- `be2_periodic/src/state/BE2_pack_qfield.m`
- `be2_periodic/src/state/BE2_unpack_qfield.m`
- `be2_periodic/src/state/BE2_compute_qbar.m`
- `be2_periodic/src/closure/BE2_closure_from_qbar_periodic.m`
- `be2_periodic/src/closure/BE2_closure_single_Qmat.m`
- `be2_periodic/src/closure/BE2_apply_block5.m`
- `be2_periodic/tests/test_BE2_shape_conventions.m`
- `be2_periodic/tests/test_BE2_Dmu_plus_jvp_direct.m`
- `be2_periodic/tests/test_BE2_c24_nonzero_sensitivity.m`
- `be2_periodic/tests/test_BE2_compute_qbar.m`
- `be2_periodic/tests/test_BE2_closure_from_qbar_periodic.m`
- `be2_periodic/tests/test_BE2_closure_projection_policy.m`
- `be2_periodic/reports/codex_report_round_03.md`

## 3. Shape 约定说明

已新增 `docs/SHAPE_CONVENTIONS.md`。本项目统一采用：

- scalar field: `Ny x Nx`
- q-field: `Ny x Nx x 5`
- v-field: `Ny x Nx x 3`
- packed q-only vector: grid-major interleaved five-component order
  `qvec(1:5:end)=q1(:), ..., qvec(5:5:end)=q5(:)`
- full state: grid-major interleaved
  `[q1,q2,q3,q4,q5,v1,v2,v3]`

新增 `BE2_pack_qfield` / `BE2_unpack_qfield` 作为 q-only packed vector 的统一转换工具。`test_BE2_shape_conventions` 已验证 `ops` 网格尺寸、q/v 打包解包和 Fourier derivative 输出尺寸。

## 4. Dmu_plus_jvp 直接中心差分审计误差

`test_BE2_Dmu_plus_jvp_direct` 使用非平凡平滑周期 q-field、平滑随机方向 `h`、`params.c24=0.05`、`opts.debug_c24_zero=false`。

```text
relative_error = 2.222282520907585e-09
absolute_error = 9.821740504234455e-10
fd_epsilon = 1e-06
```

中心差分只出现在测试中。

## 5. c24 非零敏感性测试结果

`test_BE2_c24_nonzero_sensitivity` 对有非零空间梯度的周期 q-field 比较 `c24=0.05` 与 `c24=0`：

```text
mu_diff_norm = 0.05506947706574539
Dmu_diff_norm = 0.02716178537904648
mu_relative_diff = 0.007104601810656745
Dmu_relative_diff = 0.009035508728993794
```

该测试防止 `BE2_mu_plus` 或 `BE2_Dmu_plus_jvp` 静默丢失 `c24` 项。

## 6. qbar 二阶外推测试结果

`BE2_compute_qbar` 实现：

```matlab
qbar = 1.5*q_cur - 0.5*q_prev;
```

不在该函数内做 Q 投影。`test_BE2_compute_qbar` 结果：

```text
constant_error = 6.938893903907228e-18
extrapolation_errors = [0.0040433775 0.00098341565 0.00024244852 6.0191143e-05]
extrapolation_ratios = [4.1115651 4.0561834 4.0279766]
no_projection_error = 0
```

误差随 `dt` 减半呈约 4 倍下降，符合二阶外推。

## 7. closure/mobility wrapper 实现说明

`BE2_closure_from_qbar_periodic(qbar, params, opts)` 输入 `Ny x Nx x 5` 的 qbar：

1. 调用 `BE2_project_Qfield_qepsilon(qbar, opts.epsilon_projection)` 得到 `qbar_proj`。
2. 只使用 `qbar_proj` 构造 closure/mobility。
3. 逐点将 q-vector 转成 3x3 Q 矩阵，排序特征值/特征向量。
4. 调用旧 MATLAB 解析 closure 核心 `M4tensor_Q`，不修改旧文件。
5. 输出 `M`, `M_inv`, `N`, `M4` 为 `Ny x Nx x 5 x 5` 局部 block 数组。

`N` 对应旧代码中的 `m4P` block。`BE2_apply_block5` 支持将这些 block 作用到 q-field 或 packed q-only vector。

## 8. Projection diagnostics

`test_BE2_closure_from_qbar_periodic` 中轻微越界 qbar 触发投影：

```text
projection_count = 16
max_correction_inf = 1.7334092822136504e-01
region_counts = [0 0 0 0 0 0 16]
```

`test_BE2_closure_projection_policy` 验证：

```text
raw_qbar_error = 0
raw_after_error = 0
projected_change_inf = 0.8599999999999999
interior_projection_error = 1.387778780781446e-17
inadmissible_projection_count = 16
interior_projection_count = 0
```

即 `BE2_compute_qbar` 不投影，closure wrapper 内部投影，且不永久覆盖原始 qbar。

## 9. Closure diagnostics

小网格 closure 诊断：

```text
num_points = 16
num_failed = 0
min_eig_M = 2.8123242658204515e-02
min_eig_M_inv = 2.6385018802967819e-01
max_cond_M = 1.3476502551340840e+02
```

closure block 均为有限值，`M` 与 `M_inv` 局部最小特征值为正。

## 10. 禁止修改文件状态

未修改 `../matlab/` 原一阶代码。旧 closure 函数仅被 wrapper 调用。

## 11. Forbidden 文件审计

未新增以下 forbidden 文件：

- `BE2_residual_second_order_periodic.m`
- `BE2_jvp_second_order_periodic.m`
- `BE2_step2_periodic.m`
- `BE2_newton_gmres_periodic.m`

审计未发现 residual、stepper、Newton-GMRES 文件，也未发现 Legendre/LGL 二阶导数调用。生产路径没有有限差分 JVP；中心差分只在测试文件中。

## 12. 不确定问题

- `BE2_closure_from_qbar_periodic` 逐点调用旧 `M4tensor_Q`，小网格测试通过；大网格性能尚未优化。
- 当前 closure block 存储为 `Ny x Nx x 5 x 5`，后续 residual 若需要旧 `BE_block5` 结构，可在下一轮增加轻量转换器。
- 旧 `M4tensor_Q` 的 BFGS 容差和迭代上限保持原样，本轮未修改。

## 13. 下一轮建议

- 在实现二阶 residual 前，先定义 residual 输入结构，明确 raw `qbar` 与 projected closure `qbar_proj` 的生命周期。
- 将 `M/N/M4` block 的 divergence 或 contraction 操作先做独立局部测试，再接入完整 Q/momentum residual。
- 继续推迟 stepper、Newton-GMRES 和完整 JVP 求解器，直到 residual 单元装配通过。

## 测试结果

执行：

```text
matlab -batch "cd('/home/zhx/Desktop/project_root/be2_periodic'); startup_be2; run_all_tests_be2"
```

结果：16 个 `test_BE2_*.m` 全部通过。
