# Codex Report Round 02

## 1. 修改文件列表

- `be2_periodic/src/config/BE2_default_params.m`
  - 新增 `c02,c21,c22,c24` 默认参数。
  - 默认 `c24 = 0.05`，不采用 `c24=0` 简化路径。
- `be2_periodic/src/config/BE2_default_options.m`
  - 新增 `debug_c24_zero = false`。

## 2. 新增文件列表

- `be2_periodic/src/chemistry/BE2_mu_plus.m`
- `be2_periodic/src/chemistry/BE2_mu_minus.m`
- `be2_periodic/src/chemistry/BE2_Dmu_plus_jvp.m`
- `be2_periodic/src/quadrature/BE2_Iplus_radau_periodic.m`
- `be2_periodic/src/quadrature/BE2_Iplus_radau_periodic_jvp.m`
- `be2_periodic/tests/test_BE2_mu_wrappers.m`
- `be2_periodic/tests/test_BE2_Iplus_radau.m`
- `be2_periodic/tests/test_BE2_Iplus_radau_jvp.m`
- `be2_periodic/reports/codex_report_round_02.md`

## 3. 公式来源

- `BE2_mu_plus`：从 `matlab/nu_plus_legendre.m` 的完整五分量 `nu_plus` 公式迁移。熵导数使用 `Quasi_entropy2_dec1(qvec)`；空间导数由 `BE2_periodic_derivatives` 的 Fourier 一阶/二阶导数替代旧 LGL 导数。
- `BE2_mu_minus`：从 `matlab/nu_minus_legendre.m` 迁移，但接口改为 q-only 五分量场，不再要求 8 分量状态。
- `BE2_Dmu_plus_jvp`：按 `matlab/Jacobi_G_legendre.m` 中 `Partial_mu` 的解析方向导数结构迁移。熵 Hessian 作用使用旧一阶解析函数 `Quasi_entropy2_dec2(qvec) * hvec`；其余 Laplace、`c22`、`c24` 梯度收缩和三因子梯度项用显式产品法则实现。

## 4. c24 支持状态

已完整支持本轮迁移范围内的 `c24` 项。默认 `debug_c24_zero=false`，且默认参数 `c24` 非零。只有用户显式设置 `opts.debug_c24_zero=true` 时才临时置零调试。

## 5. Iplus Radau 说明

实现公式：

```matlab
Q_r = s_r*q_new + (1-s_r)*q_old
Iplus = sum_r w_r * BE2_mu_plus(Q_r)
```

`[s,w]` 严格来自 `BE2_radau01_rule(opts.radau_nq)`，默认 `opts.radau_nq=5`，节点包含 `s=1`。`aux` 保存：

- `aux.s`, `aux.w`
- `aux.radau_nq`
- `aux.q_stages`
- `aux.mu_stages`
- `aux.stage_shape`

`nq=5` 测试节点：

```text
s = [0.057104196 0.27684301 0.58359043 0.86024014 1]
w = [0.14371356 0.28135602 0.31182652 0.2231039 0.04]
```

字段接口采用 Round 01 Fourier 布局 `Ny x Nx x 5`，也支持五分量交错 packed vector。

## 6. JVP 测试误差

`test_BE2_Iplus_radau_jvp.m` 覆盖 `nq=2,3,5`，中心差分只在测试中使用。

```text
nq = [2 3 5]
relative_errors = [4.4504368e-09 3.3534501e-09 2.6848730e-09]
max_relative_error = 4.450436848919432e-09
max_absolute_error = 7.271274832243435e-10
fd_epsilon = 1e-06
```

## 7. 有限差分生产路径

没有有限差分生产路径。`BE2_Dmu_plus_jvp` 和 `BE2_Iplus_radau_periodic_jvp` 都使用解析 JVP。中心差分只出现在 `test_BE2_Iplus_radau_jvp.m`。

## 8. 禁止修改文件状态

未修改 `matlab/` 原一阶代码，未修改 `reference/main_second_order.tex`，未新增或实现二阶 residual、二阶 step2/time stepper、Newton-GMRES、算子分裂或 Dirichlet/LGL 二阶格式。

审计命令未发现 `residual/step2/stepper/newton/gmres` 新文件，也未在 `be2_periodic/src` 中发现 Legendre/LGL 导数调用。

## 9. 不确定问题

- `BE2_Dmu_plus_jvp` 的熵 Hessian 作用依赖 `startup_be2` 加入的旧 `matlab/Quasi_entropy2_dec2.m` 解析函数；本轮未复制或修改该旧函数。
- 本轮只实现局部 chemistry、Radau 积分和解析方向导数；尚未接入二阶 residual 或完整时间推进。

## 10. 下一轮建议

- 在 Round 03 之前先固定 q-only/packed vector 在二阶 residual 中的统一形状约定。
- 若下一轮开始实现 residual，应优先添加只装配化学势积分项的局部 residual 单元测试，再接入速度投影或完整系统。
- Newton-GMRES 和完整 JVP 求解器仍应延后到 residual 与时间推进器接口稳定之后。

## 测试结果

执行：

```text
matlab -batch "cd('/home/zhx/Desktop/project_root/be2_periodic'); startup_be2; run_all_tests_be2"
```

结果：10 个 `test_BE2_*.m` 全部通过。
