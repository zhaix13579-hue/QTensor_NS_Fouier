# Codex Report Round 01

## 1. 本轮目标

按 `CODEX_ROUND_01_GUIDANCE.md` 建立 `be2_periodic/` 周期二阶 MATLAB 原型的基础项目骨架，并实现 Round 01 允许的基础工具：

- Q 五分量映射和状态打包；
- 周期 Fourier 导数、散度、梯度、Laplacian 和 Poisson 求解；
- `[0,1]` 右 Gauss-Radau 求积；
- `Q_epsilon` 特征值投影和 Q 场投影；
- 周期 CN 二阶压力投影；
- 上述模块的硬断言测试。

本轮没有实现二阶 residual、JVP、Newton-GMRES 或时间推进器。

## 2. 修改文件列表

没有修改旧文件 `matlab/`、`main.tex`、`reference_Projection_method.zip` 或 `reference_Projection_method/`。

本轮在 `be2_periodic/` 内新增文件；`be2_periodic/reports/codex_report_round_00.md` 保持不变。

## 3. 新增文件列表

```text
be2_periodic/README.md
be2_periodic/startup_be2.m
be2_periodic/run_all_tests_be2.m
be2_periodic/docs/FORMULA_SPEC.md
be2_periodic/docs/TEST_PROTOCOL.md
be2_periodic/docs/Q_ADMISSIBILITY_SPEC.md
be2_periodic/reference/main_second_order.tex
be2_periodic/src/config/BE2_default_params.m
be2_periodic/src/config/BE2_default_options.m
be2_periodic/src/state/BE2_q5_to_Qmat.m
be2_periodic/src/state/BE2_Qmat_to_q5.m
be2_periodic/src/state/BE2_pack_state.m
be2_periodic/src/state/BE2_unpack_state.m
be2_periodic/src/ops/BE2_periodic_operators.m
be2_periodic/src/ops/BE2_periodic_derivatives.m
be2_periodic/src/ops/BE2_periodic_poisson_solve.m
be2_periodic/src/ops/BE2_periodic_divergence.m
be2_periodic/src/ops/BE2_periodic_gradient.m
be2_periodic/src/ops/BE2_periodic_laplacian.m
be2_periodic/src/quadrature/BE2_radau01_rule.m
be2_periodic/src/admissibility/BE2_qepsilon_constants.m
be2_periodic/src/admissibility/BE2_project_lambda_qepsilon.m
be2_periodic/src/admissibility/BE2_project_Qmat_qepsilon.m
be2_periodic/src/admissibility/BE2_project_Qfield_qepsilon.m
be2_periodic/src/projection/BE2_project_velocity_second_order.m
be2_periodic/tests/test_BE2_state_pack_unpack.m
be2_periodic/tests/test_BE2_radau01_rule.m
be2_periodic/tests/test_BE2_periodic_derivatives.m
be2_periodic/tests/test_BE2_periodic_poisson_solve.m
be2_periodic/tests/test_BE2_projection_second_order.m
be2_periodic/tests/test_BE2_project_lambda_qepsilon.m
be2_periodic/tests/test_BE2_project_Qfield_qepsilon.m
be2_periodic/reports/codex_report_round_01.md
```

## 4. 关键实现说明

Project entry:

- `startup_be2.m` adds `src/`, `tests/`, and read-only dependency `../matlab` to the MATLAB path.
- `run_all_tests_be2.m` finds every `tests/test_BE2_*.m`, runs each test, hard-fails on any error, and prints returned diagnostic fields.

State:

- `BE2_q5_to_Qmat.m` and `BE2_Qmat_to_q5.m` implement the exact MATLAB/C++ five-component Q convention.
- `BE2_pack_state.m` and `BE2_unpack_state.m` use the interleaved state `[q1,...,q5,v1,v2,v3]` at each grid point.

Periodic ops:

- `BE2_periodic_operators.m` builds non-duplicated endpoint grids and FFT wave numbers.
- `BE2_periodic_derivatives.m` implements `dx`, `dy`, and `lap` using `fft2/ifft2`.
- `BE2_periodic_poisson_solve.m` solves `Delta phi = rhs` with `phi_hat = -rhs_hat ./ K2` and zero mean.
- `BE2_periodic_divergence.m` uses `dx(v1)+dy(v2)`, while `v3` is ignored for incompressibility.

Quadrature:

- `BE2_radau01_rule.m` generates right Gauss-Radau nodes from roots of `P_n(x)-P_{n-1}(x)`, maps them to `[0,1]`, includes `s(end)=1`, and computes weights by integrating Lagrange basis polynomials.

Admissibility:

- `BE2_project_lambda_qepsilon.m` translates the C++ seven-region `projection2_qepsilon` formula.
- `BE2_project_Qmat_qepsilon.m` symmetrizes Q, removes trace, eigensorts, projects eigenvalues, reconstructs Q, then symmetrizes and trace-corrects again.
- `BE2_project_Qfield_qepsilon.m` applies matrix projection pointwise and reports `projection_count`, correction norms, region counts, and epsilon.

Pressure projection:

- `BE2_project_velocity_second_order.m` implements CN pressure correction:
  `phi=(p_new-p_old)/2`, `Delta phi=rho_s/dt*div(v_tilde)`, `v_new=v_tilde-dt/rho_s*grad(phi)`, `p_new=p_old+2*phi`.
- Only `v1` and `v2` are corrected; `v3` is unchanged.
- Pressure is returned with zero mean gauge.

## 5. 运行的测试命令

```bash
matlab -batch "cd('/home/zhx/Desktop/project_root/be2_periodic'); startup_be2; run_all_tests_be2"
```

Additional diagnostic extraction:

```bash
matlab -batch "cd('/home/zhx/Desktop/project_root/be2_periodic'); startup_be2; r=test_BE2_radau01_rule(); format long e; disp(r.polynomial_accuracy_table);"
```

Forbidden-module audit:

```bash
find be2_periodic -type f \( -name '*residual*' -o -name '*jvp*' -o -name '*newton*' -o -name '*gmres*' -o -name '*step2*' -o -name '*stepper*' \) -print
```

Forbidden old-code write audit:

```bash
find matlab reference_Projection_method -type f -newer be2_periodic/reference/main_second_order.tex -print
```

## 6. 测试结果

`startup_be2; run_all_tests_be2` passed all 7 required tests.

```text
test_BE2_periodic_derivatives: PASS
test_BE2_periodic_poisson_solve: PASS
test_BE2_project_Qfield_qepsilon: PASS
test_BE2_project_lambda_qepsilon: PASS
test_BE2_projection_second_order: PASS
test_BE2_radau01_rule: PASS
test_BE2_state_pack_unpack: PASS
```

No forbidden residual/JVP/Newton/GMRES/time-stepper files were found by the audit command.

## 7. 数值诊断

Radau rule diagnostics:

```text
Columns: [nq, endpoint_error, weight_sum_error, max_poly_error]
1   0   0   0
2   0   0   5.551115123125783e-17
3   0   0   5.551115123125783e-17
5   0   0   6.106226635438361e-16
min_weight = 4.000000000000009e-02
```

Fourier derivative errors:

```text
dx_relative_error        = 1.601699725629442e-15
dy_relative_error        = 2.228322455286505e-15
laplacian_relative_error = 5.687257016195208e-15
paged_relative_error     = 5.687257016195208e-15
```

Poisson sign test:

```text
relative_poisson_error            = 1.136404339594952e-15
sign_error_for_negative_solution  = 2
mean_phi_numeric                  = 6.911788849595091e-19
poisson_residual_rel              = 2.495441709870724e-15
```

Pressure projection:

```text
general_div_before_norm           = 65.65851049178622
general_div_after_norm            = 1.502997902602329e-13
general_div_reduction_ratio       = 2.289113614282116e-15
general_v3_change_inf             = 0
pressure_mean                     = -1.994931997373328e-17
poisson_residual_rel              = 2.364201969373411e-15
divfree_div_before_norm           = 1.35183995846921e-13
divfree_div_after_norm            = 1.323257495804783e-13
divfree_velocity_relative_change  = 2.124952049970426e-16
```

Q_epsilon projection diagnostics:

```text
lambda seven-region coverage:
region_seen                  = [1 1 1 1 1 1 1]
max_sum_error                = 0
max_bound_error              = 0
max_idempotence_error        = 0
feasible_change_inf          = 0

Qfield projection:
projection_count             = 4
region_counts                = [4 0 0 2 0 0 2]
max_correction_inf           = 0.3766666666666666
mean_correction_inf          = 0.1354166666666667
max_symmetry_inf             = 0
max_trace_abs                = 2.775557561562891e-17
max_lower_bound_error        = 0
max_upper_bound_error        = 0
```

Q mapping and pack/unpack:

```text
vector_roundtrip_inf = 0
vector_symmetry_inf  = 0
vector_trace_abs     = 6.938893903907228e-18
field_roundtrip_inf  = 1.387778780781446e-17
field_symmetry_inf   = 0
field_trace_abs      = 1.387778780781446e-17
pack_q_inf           = 0
pack_v_inf           = 0
```

## 8. 是否修改了禁止修改的文件

没有修改 `../matlab/` 下任何文件。

没有修改 `main.tex`。

没有修改 `reference_Projection_method.zip` 或 `reference_Projection_method/` 下任何文件。

`main.tex` 按 Round 01 指导机械复制为 `be2_periodic/reference/main_second_order.tex`。

## 9. 不确定问题

1. `BE2_project_velocity_second_order.m` 当前对 `p_new` 强制零均值 gauge；这符合周期 Poisson 约定，但后续若要对接外部压力历史，需要确认是否总是清除压力常数。
2. Round 02 的 chemistry wrappers 应优先迁移完整 MATLAB `c24` 公式，还是先做 C++ 参考里的 `c24=0` 简化版本，需要审查决定。
3. `Qfield` 测试验证了 wrapper 的 `region_counts` 汇总正确；七区域完整覆盖由 `test_BE2_project_lambda_qepsilon.m` 负责。

## 10. 下一轮建议

Round 02 建议实现 Radau `I_plus` 和 chemistry wrappers：

- `BE2_mu_plus.m`
- `BE2_mu_minus.m`
- `BE2_Dmu_plus_jvp.m`
- `BE2_Iplus_radau_periodic.m`
- `BE2_Iplus_radau_periodic_jvp.m`
- `tests/test_BE2_Iplus_radau.m`

仍不要写二阶 residual 或 Newton-GMRES，直到 chemistry/JVP 的解析接口被单独测试清楚。

