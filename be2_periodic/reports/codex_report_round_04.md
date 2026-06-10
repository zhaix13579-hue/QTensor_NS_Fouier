# Codex Report Round 04

## 1. 修改文件列表

- `be2_periodic/src/config/BE2_default_options.m`
  - 新增 `use_projected_qbar_everywhere=false`，作为将来显式改变 qbar 使用策略的开关。

## 2. 新增文件列表

- `be2_periodic/docs/Q_RESIDUAL_SPEC.md`
- `be2_periodic/src/state/BE2_compute_vbar.m`
- `be2_periodic/src/residual/BE2_make_Q_residual_context_periodic.m`
- `be2_periodic/src/residual/BE2_advect_qfield_periodic.m`
- `be2_periodic/src/residual/BE2_kappa_from_v_periodic.m`
- `be2_periodic/src/residual/BE2_kappaTN_projection_periodic.m`
- `be2_periodic/src/residual/BE2_residual_Q_second_order_periodic.m`
- `be2_periodic/tests/test_BE2_compute_vbar.m`
- `be2_periodic/tests/test_BE2_advect_qfield_periodic.m`
- `be2_periodic/tests/test_BE2_kappa_from_v_periodic.m`
- `be2_periodic/tests/test_BE2_kappaTN_projection_periodic.m`
- `be2_periodic/tests/test_BE2_Q_residual_context.m`
- `be2_periodic/tests/test_BE2_residual_Q_second_order_smoke.m`
- `be2_periodic/tests/test_BE2_residual_Q_zero_velocity_terms.m`
- `be2_periodic/reports/codex_report_round_04.md`

## 3. vbar 二阶外推测试结果

`BE2_compute_vbar` 实现：

```matlab
vbar = 1.5*v_cur - 0.5*v_prev;
```

不做投影或修正。`test_BE2_compute_vbar` 结果：

```text
constant_error = 5.551115123125783e-17
extrapolation_errors = [0.0018992214 0.00048854256 0.0001238877 3.1193053e-05]
extrapolation_ratios = [3.8875249 3.9434307 3.9716439]
no_projection_error = 0
```

`dt` 减半时误差约 4 倍下降，符合二阶外推。

## 4. Advection 测试结果

`BE2_advect_qfield_periodic(v,q,ops)` 实现：

```text
adv_q_j = v1*dx(q_j) + v2*dy(q_j), j=1,...,5
```

`v3` 不参与 advection，空间导数来自 `BE2_periodic_derivatives`。

`test_BE2_advect_qfield_periodic` 结果：

```text
constant_error = 0
dx_relative_error = 0
dy_relative_error = 0
mixed_relative_error = 0
```

## 5. kappa 定义和测试结果

`BE2_kappa_from_v_periodic(v,ops)` 输出 `Ny x Nx x 3 x 3`：

```text
kappa_{i1} = dx(v_i)
kappa_{i2} = dy(v_i)
kappa_{i3} = 0
```

该约定与旧 `computeKappaTNProjection_legendre.m` 中 `vx{a}=dx(v_a)`、`vy{a}=dy(v_a)` 的使用一致。

`test_BE2_kappa_from_v_periodic` 结果：

```text
constant_error = 0
row_relative_errors = [0 0 0]
third_column_error = 0
v3_dx_norm = 67.88225099390856
v3_dy_norm = 45.25483399593904
```

第三行保留 `v3` 的 x/y 导数，第三列为 0。

## 6. kappa^T · N 五分量投影公式来源

`BE2_kappaTN_projection_periodic` 从旧 MATLAB 一阶代码
`matlab/computeKappaTNProjection_legendre.m` 迁移：

- 旧公式中的 `q_old` 固定 Q 值使用 `closure.qbar_proj`。
- 旧公式中的 `B=m4P` 使用 Round 03 wrapper 的 `closure.N`。
- 旧 LGL 一阶导数替换为周期 Fourier `BE2_kappa_from_v_periodic`。

`test_BE2_kappaTN_projection_periodic` 结果：

```text
constant_error = 0
simple_relative_error = 9.893058174545641e-17
real_closure_norm = 19.29277904043643
real_closure_projection_count = 0
```

其中 simple block 测试设置 `N(1,1)=1`，手工期望为
`KN_1 = (1/3)*dy(v2) - (2/3)*dx(v1)`，其余分量为 0。

## 7. Q residual 公式说明

新增接口：

```matlab
[RQ, terms] = BE2_residual_Q_second_order_periodic(q_new, v_tilde_new, q_cur, ctx, ops, params, opts)
```

只装配 Q 方程。`terms` 为可选测试/诊断输出。

默认 Q residual：

```text
R_Q =
q_new
+ dt/2 * [v_tilde_new · grad(qbar_raw)]
+ dt   * [Mbar * Iplus(q_new,q_cur)]
- c*dt/2 * [kappa(v_tilde_new)^T · Nbar]
-
{
q_cur
- dt/2 * [v_cur · grad(qbar_raw)]
+ dt   * [Mbar * mu_minus(qbar_raw)]
+ c*dt/2 * [kappa(v_cur)^T · Nbar]
}
```

Context policy:

- `qbar_raw = 1.5*q_cur - 0.5*q_prev`
- closure/mobility uses `qbar_proj`
- `grad_qbar` and `mu_minus_bar` use raw `qbar_raw` by default
- `qbar_proj` does not overwrite `qbar_raw`
- `dt = params.dt`
- `c = params.c`

`test_BE2_residual_Q_second_order_smoke` 结果：

```text
residual_norm = 0.007604326170936718
qbar_after_error = 0
projection_count = 0
zero_velocity_term = 0
Iplus_degenerate_relative_error = 3.583922984177382e-16
```

## 8. Zero-velocity residual 拆项测试结果

`test_BE2_residual_Q_zero_velocity_terms` 设置
`v_cur = v_prev = v_tilde_new = 0`，验证 residual 只剩：

```text
q_new + dt*Mbar*Iplus - q_cur - dt*Mbar*mu_minus_bar
```

结果：

```text
algebra_relative_error = 6.838829454857303e-18
zero_velocity_terms_inf = 0
residual_norm = 0.004653943549940983
manual_norm = 0.004653943549940982
```

## 9. 是否修改禁止文件

未修改 `../matlab/` 原一阶代码。旧代码仅用于公式来源和 closure 核心调用。

## 10. Forbidden 文件审计

未新增 momentum residual、完整 coupled residual、二阶 stepper、Newton-GMRES、JVP 求解器或算子分裂文件。

新增的 residual 文件仅为本轮允许的 Q 方程 residual：

```text
be2_periodic/src/residual/BE2_residual_Q_second_order_periodic.m
```

生产路径没有有限差分；中心差分仍只存在于测试文件。

## 11. 不确定问题

- `kappa^T · N` 使用 `closure.qbar_proj` 和 `closure.N` 对应旧 `q_old` 与 `m4P`。这是基于 Round 03 中 `N=m4P` 的约定；后续若文档改名，应同步更新函数注释。
- 当前只装配 Q residual，没有 momentum residual，因此还没有验证完整 coupled system 的守恒或能量性质。
- `opts.use_projected_qbar_everywhere` 已提供显式开关，但默认关闭；本轮测试覆盖默认 raw-qbar 策略。

## 12. 下一轮建议

- 在实现 momentum residual 前，先独立实现并测试 `div(N mu)` 与 `div(kappa M4)` 的周期 Fourier 版本。
- 若要接入完整 residual，建议先做 `Q-only + frozen velocity` 集成测试，再接入 momentum 方程。
- 继续推迟 stepper、Newton-GMRES 和完整 JVP，直到 coupled residual 的局部项都单独验证通过。

## 测试结果

执行：

```text
matlab -batch "cd('/home/zhx/Desktop/project_root/be2_periodic'); startup_be2; run_all_tests_be2"
```

结果：23 个 `test_BE2_*.m` 全部通过。
