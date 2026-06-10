# Codex Report Round 00

## 1. 本轮目标

按 `CODEX_BE2_PERIODIC_GUIDANCE.md` 执行 Round 00：只读调研现有一阶 MATLAB 项目、二阶格式 TeX 文档和 `reference_Projection_method.zip`/解压目录中的 C++ 参考实现，为后续 `be2_periodic/` 周期二阶 MATLAB 原型给出结构判断和 Round 01 新增文件建议。

说明：根目录未发现 `main(2).tex`，当前只有 `main.tex`。本报告按当前可见文件 `main.tex` 作为二阶格式文档阅读，并把该文件名差异列入不确定问题。

## 2. 修改文件列表

Round 00 未修改 `matlab/`、`main.tex`、`reference_Projection_method.zip` 或 C++ 参考代码。

为交付本轮报告，仅创建/写入：

- `be2_periodic/reports/codex_report_round_00.md`

## 3. 新增文件列表

- `be2_periodic/reports/codex_report_round_00.md`

## 4. 关键实现说明

### 4.1 当前一阶 MATLAB 主入口是什么？

当前一阶 MATLAB 项目是 Legendre-Gauss-Lobatto + Dirichlet 边界的一阶格式工程。入口关系如下：

- 用户层入口：`matlab/run_dirichlet_legendre.m`
- 传统主脚本：`matlab/Qtensor_flow2D_main_legendre.m`
- 参数化运行入口：`matlab/run_dirichlet_legendre_case.m`

`matlab/README.md` 明确写明运行 `run_dirichlet_legendre`，主脚本是 `Qtensor_flow2D_main_legendre.m`。`Qtensor_flow2D_main_legendre.m` 负责设置 `params`、`run_opts`、`solver_opts`、`init_opts`，然后调用 `run_dirichlet_legendre_case(...)`。

### 4.2 当前一阶单步函数是什么？

当前一阶单步函数是：

- `matlab/Qtensor_flow2D_step_legendre.m`

它的未知量是每个 LGL 节点上的 8 分量交错状态：

```text
[q1, q2, q3, q4, q5, v1, v2, v3]
```

该单步函数内部完成：

- 构造 Dirichlet 边界状态；
- 用当前 Q 的特征分解构造闭包块 `M, M_inv, m4P, Q4`；
- 组装右端 `b_right_vec_legendre(...)`；
- 以 `residual_legendre(...)` 作为 Newton 非线性残差；
- 用 `Jacobi_G_legendre(...)` 作为 GMRES 的解析 Jacobian-vector action；
- Newton 更新后用 `Quasi_entropy2_Flag(...)` 做物理可行 line search；
- 最后调用 `BE_pressure_project_legendre(...)` 做 Dirichlet/LGL 压力投影。

### 4.3 残差、Jacobian/JVP、closure 函数在哪里？

残差相关：

- `matlab/Qtensor_flow2D_step_legendre.m`
  - 局部函数 `residual_legendre(...)`：`b_left_vec_legendre(...) - b_right_vec_legendre(...)`，并把边界行替换为 `q_i - g_i(t)`。
- `matlab/b_left_vec_legendre.m`
  - 一阶格式隐式左端，包含 `nu_plus_legendre(...)`、Q 方程中 `M*nu_plus`、速度方程中隐式粘性项、`computeDivNMuS_legendre(...)`、`computeDivKappaM4_legendre(...)`、`computeKappaTNProjection_legendre(...)`。
- `matlab/b_right_vec_legendre.m`
  - 一阶格式显式右端，包含 `nu_minus_legendre(...)`、压力梯度、显式 `div(N*mu_minus)` 和 `grad(Q)*mu_minus`。

Jacobian/JVP 相关：

- `matlab/Jacobi_G_legendre.m`
  - 一阶 Legendre-Dirichlet residual 的解析方向导数，不是有限差分。
  - 处理 Dirichlet 边界 identity rows。
  - 调用同一套 Legendre 导数和张量展开结构。

closure 相关：

- `matlab/M4tensor_Q.m`
  - 单点四阶拟熵闭包，输入局部 Q 的特征值/特征向量，输出 `M, M_inv, m4P, Q4, a_now`。
- `matlab/Qtensor_flow2D_step_legendre.m`
  - 局部函数 `build_closure_matrices_legendre(...)` 对所有网格点调用 `M4tensor_Q(...)`，再用 `BE_block5_create(...)` 形成 block5 存储。
- `matlab/BE_closure_basis_matrices.m`
  - 提供 `X1,...,X6` 常数矩阵。
- `matlab/bfgs.m`、`matlab/LineSearch.m`、`matlab/quasi_entropy4.m`
  - `M4tensor_Q(...)` 的局部三变量拟熵优化依赖。
- `matlab/Quasi_entropy2.m`、`matlab/Quasi_entropy2_dec1.m`、`matlab/Quasi_entropy2_dec2.m`、`matlab/Quasi_entropy2_Flag.m`
  - 二阶拟熵、梯度/Hessian 和物理区域检查。

### 4.4 q1,...,q5 的排列和 Q 张量映射在哪里定义？

状态排列：

- `matlab/BE_pack_state_legendre.m`
  - 将 `Q(:,:,1:5)` 和 `V(:,:,1:3)` 打包为 8 分量交错向量：
    `qv(1:8:end)=q1`, ..., `qv(5:8:end)=q5`, `qv(6:8:end)=v1`, `qv(7:8:end)=v2`, `qv(8:8:end)=v3`。
- `matlab/BE_state_indices.m`
  - 返回 8 分量状态中的 Q 分量索引和速度分量索引。
- 多个化学势函数用 5 分量向量排列：
  - `nu_plus_legendre.m` 使用 `q(1:5:end)` 到 `q(5:5:end)`；
  - `Quasi_entropy2_dec1.m`、`Quasi_entropy2_dec2.m`、`Quasi_entropy2_dec2_block5.m` 同样使用 5 分量交错 Q-only 排列。

Q 张量映射：

`main.tex` 的 `eq:prelim-Q-matrix`、`matlab/BE_q_eigenvalue_range.m`、`matlab/BE_eigenframe_from_state.m`、`matlab/Eigenvector.m` 和 C++ `reference_Projection_method/src/mobility.cpp` 的 `q_tensor_at(...)` 一致采用：

```text
Q = [ 2/3*q1,       1/2*q3,          1/2*q4;
      1/2*q3,       q2 - 1/3*q1,     1/2*q5;
      1/2*q4,       1/2*q5,         -q2 - 1/3*q1 ]
```

反变换在 `matlab/BE_make_uniaxial_q.m` 和 C++ `include/legendre_utils.hpp::q_from_director(...)` 中体现：

```text
q1 = 3/2 * Q11
q2 = Q22 + 1/3*q1
q3 = 2*Q12
q4 = 2*Q13
q5 = 2*Q23
```

Round 01 必须把这套映射独立实现为 `BE2_q5_to_Qmat.m` 和 `BE2_Qmat_to_q5.m`，不要改排列。

### 4.5 现有 MATLAB 中哪些函数可复用到周期二阶版本？

可直接或经轻量包装复用的数学/局部模块：

- `BE_make_uniaxial_q.m`
  - 初值构造的五分量映射可复用。
- `BE_q_eigenvalue_range.m`、`BE_eigenframe_from_state.m`、`Eigenvector.m`
  - Q 矩阵映射和特征分解逻辑可复用，但 Round 01 更建议写周期项目自己的 `q5_to_Qmat`/`Qmat_to_q5`，避免 8 分量 Dirichlet 状态耦合。
- `Quasi_entropy2.m`、`Quasi_entropy2_dec1.m`、`Quasi_entropy2_dec2.m`、`Quasi_entropy2_dec2_block5.m`、`Quasi_entropy2_Flag.m`
  - 准熵、梯度/Hessian、物理可行性检查可复用；注意输入长度有 5 分量和 8 分量两种约定。
- `quasi_entropy4.m`、`bfgs.m`、`LineSearch.m`
  - 单点四阶闭包优化可复用。
- `BE_closure_basis_matrices.m`、`M4tensor_Q.m`
  - `X1,...,X6` 和单点 `M/M_inv/m4P/Q4` 闭包可复用；后续应把外层装配改成周期项目自己的 `BE2_closure_from_qbar_periodic.m`。
- `BE_block5_create.m`、`BE_block5_matvec.m`、`BE_block5_fields.m`、`BE_block5_cache_key.m`
  - block5 存储和 matvec 可复用，有助于不装配大型稀疏块对角矩阵。
- `nu_plus_legendre.m`、`nu_minus_legendre.m`
  - 五分量化学势显式展开可作为公式来源；但它们调用 `BE_legendre_derivatives(...)`，周期版本需要改接 Fourier 导数接口。
- `computeKappaTNProjection_legendre.m`、`computeDivNMuS_legendre.m`、`computeDivKappaM4_legendre.m`
  - 张量耦合分量展开可作为公式来源；但内部导数和缓存绑定 `ops.n/ops.Length/BE_legendre_derivatives`，不能原样用于周期项目。
- `TotalEnergy_legendre.m`、`compute_total_energy_from_state_legendre.m`
  - 能量公式可参考，空间积分和导数必须换成周期/Fourier 版本。
- `relative_state_change_legendre.m`、`relative_energy_change_legendre.m`、`BE_check` 风格测试文件
  - 诊断/测试风格可参考。

### 4.6 哪些函数只适合 Dirichlet/LGL，不能直接复用？

强绑定 Dirichlet/LGL 或当前一阶格式，不能直接放进周期二阶原型：

- `BE_legendre_operators.m`、`BE_legendre_derivatives.m`
  - LGL 节点、LGL 权重、矩阵微分；周期项目应使用 Fourier 谱导数。
- `BE_default_dirichlet_bc.m`、`BE_dirichlet_state.m`、`BE_apply_dirichlet_state.m`
  - Dirichlet 边界数据和边界行强制。
- `BE_state_boundary_indices.m`
  - 只服务边界行替换。
- `initial_BE_dirichlet_legendre.m`、`run_dirichlet_legendre.m`、`run_dirichlet_legendre_case.m`、`Qtensor_flow2D_main_legendre.m`
  - Dirichlet/LGL 驱动和初始化。
- `Qtensor_flow2D_step_legendre.m`
  - 单步框架是一阶 + Dirichlet 边界 + LGL 压力投影；可以参考 Newton/GMRES 组织方式，但不能直接复用为周期二阶 residual。
- `BE_pressure_project_legendre.m`、`BE_velocity_divergence_legendre.m`
  - Dirichlet/LGL 压力修正，含边界 clamp、Neumann 行替换和 interior cleanup；周期版本应按 Fourier Poisson 零均值压力投影重写。
- `BE_stepfile_*`、`BE_trajectory_*`、`interactive_dirichlet_legendre_flow_viewer.m`、`analyze_dirichlet_legendre_trajectory.m`
  - 现有 Dirichlet 轨迹 I/O 和可视化，不应作为 Round 01 依赖。
- `test_legendre_*.m`
  - 只适合旧项目测试；Round 01 应新增 `test_BE2_*.m`。

### 4.7 C++ reference_Projection_method 中哪些函数需要翻译成 MATLAB？

必须优先翻译或等价实现的 C++ 模块：

- `reference_Projection_method/src/mobility.cpp::projection2_qepsilon(...)`
  - 七区域特征值投影公式，翻译为 `src/admissibility/BE2_project_lambda_qepsilon.m`。
  - 输入特征值先做 trace-free 修正 `l -= mean(l)`。
  - 投影区域为 `lambda_i >= -1/3 + epsilon`、`lambda_i <= 2/3 - 2*epsilon`、`sum(lambda)=0`。
  - 默认 `epsilon_projection = 1e-5` 来自 `include/types.hpp::SolverParams`。
- `reference_Projection_method/src/mobility.cpp::q_tensor_at(...)`
  - 五分量到 Q 矩阵映射，翻译为 `BE2_q5_to_Qmat.m`。
- `reference_Projection_method/src/mobility.cpp::sorted_self_adjoint_eigen(...)`
  - 特征值降序、近重特征值处理、特征向量符号/右手系处理可作为 `BE2_project_Qmat_qepsilon.m` 的参考；MATLAB 第一版至少要保证特征值/特征向量一致排序，并投影后重构对称迹零 Q。
- `reference_Projection_method/src/mobility.cpp::assemble_mobility_legendre(...)`
  - 需要把“逐点 Q 特征分解 -> `projection2_qepsilon` -> `m4tensor_q` -> block5 诊断”的流程翻译为后续 `BE2_closure_from_qbar_periodic.m`。
  - Round 01 只需实现 Q_epsilon 投影和诊断，不急于实现完整 closure。
- `reference_Projection_method/src/timestepper.cpp::newton_physical_line_search(...)`
  - 翻译为 `src/admissibility/BE2_newton_physical_line_search.m`，后续 Newton-GMRES 使用。
  - 逻辑：`alpha=1`，试探 `q_trial=q-alpha*w`，若 `quasi_entropy2_flag(q_trial)` 通过则接受，否则减半，`alpha<1e-12` 失败。
- `reference_Projection_method/src/timestepper.cpp::qtensor_step_legendre_dirichlet(...)`
  - 二阶外插 `qbar = 1.5*qcur - 0.5*qprev` 的使用方式要翻译思想：`qbar` 进入 closure/mobility 装配，Newton line search 约束的是 `qnew` 本身。
  - C++ 参考还把 `mu_minus` 评估在 `qbar`，与 `main.tex` 和指导文件一致。
- `reference_Projection_method/src/timestepper.cpp::legendre_dirichlet_residual_second(...)`
  - `I_plus` 的 Radau 求和结构和 JVP 权重 `omega(r)*s(r)` 可翻译到 `BE2_Iplus_radau_periodic.m` 和 `BE2_Iplus_radau_periodic_jvp.m`。
- `reference_Projection_method/src/quadrature.cpp::gauss_radau_right_rule(...)`
  - 翻译为 `src/quadrature/BE2_radau01_rule.m`。
  - 规则：在 `[-1,1]` 求 `P_m(x)-P_{m-1}(x)` 的根，固定右端点 `x=1`，再映射到 `[0,1]`；权重通过积分 Lagrange 基函数得到。
- `reference_Projection_method/src/quadrature.cpp::newton_collocation_rule(...)`
  - 旧接口实际返回右 Gauss-Radau；MATLAB 中不应误用普通 Gauss-Legendre。
- `reference_Projection_method/include/types.hpp::SolverParams`
  - 默认参数应进入 `BE2_default_params.m`/`BE2_default_options.m`：`N_integral=5`、`epsilon_projection=1e-5`、Newton/GMRES 容差等。
- `reference_Projection_method/src/physics.cpp`
  - `mu_minus_legendre_c24_zero(...)`、`nu_plus_legendre_c24_zero(...)`、`dnu_plus_legendre_c24_zero(...)` 可作为 c24=0 的简化 C++ 对照；完整周期 MATLAB 后续仍应以现有 MATLAB `nu_plus_legendre.m`/`nu_minus_legendre.m` 和 TeX 公式为准。
- `reference_Projection_method/src/m4tensor.cpp`、`src/quasi.cpp`、`src/optimize.cpp`
  - 闭包常数矩阵、`default_a0`、BFGS 和 quasi-entropy 正定性检查可与现有 MATLAB `M4tensor_Q.m`/`quasi_entropy4.m` 相互校验。

### 4.8 建议 Round 01 新增哪些文件？

按指导文件的 Round 01 允许清单，建议只创建基础骨架、基础工具和基础测试，不写二阶 residual。建议新增：

```text
be2_periodic/startup_be2.m
be2_periodic/run_all_tests_be2.m

be2_periodic/docs/FORMULA_SPEC.md
be2_periodic/docs/TEST_PROTOCOL.md
be2_periodic/docs/Q_ADMISSIBILITY_SPEC.md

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
```

Round 01 不建议新增：

- `BE2_residual_second_order_periodic.m`
- `BE2_jvp_second_order_periodic.m`
- `BE2_step2_periodic.m`
- `BE2_newton_gmres_periodic.m`

这些应留到 Round 03/04。

### 4.9 发现哪些数学细节仍不明确，需要用户或 ChatGPT 决策？

1. 文件名差异：任务写 `main(2).tex`，当前目录只有 `main.tex`。需要确认是否 `main.tex` 就是目标二阶格式文档，还是缺少了另一个版本。
2. 二阶压力修正约定：指导文件采用 `phi=(p^{n+1}-p^n)/2`、`p^{n+1}=p^n+2*phi`；现有一阶 Dirichlet MATLAB 的 `BE_pressure_project_legendre.m` 是 `p_new=p_old+phi`。Round 01 周期投影应按指导文件实现，但后续需要确认 TeX 与代码中的压力变量缩放是否统一。
3. `mu_minus(bar_Q)` 是否需要投影：指导文件建议默认 `mu_minus(bar_Q)` 使用原始 `qbar`，仅 closure/mobility/M4 使用 `qbar_proj`。如果后续发现 `mu_minus(qbar)` 在越界时不稳定，再通过选项处理。当前 Round 01 不改变这个策略。
4. C++ 参考的 `physics.cpp` 当前只支持 `c24=0`，而 MATLAB 一阶代码和 TeX 包含完整 `c24` 项。后续 chemistry wrappers 应以完整 MATLAB/TeX 为准，还是先做 `c24=0` smoke 版本，需要明确。
5. velocity 是三分量、空间是二维周期：现有代码和 TeX 都保留 `v1,v2,v3`，空间导数只有 x/y。Round 01 周期算子应支持 3 个速度分量，但 divergence/pressure projection 只作用于 `v1,v2` 的 x/y 散度；`v3` 不参与压力修正。
6. closure 中 `M` 与 `M_inv` 的残差约定：现有 MATLAB 一阶用 `M*mu`，C++ 简化实现中残差形式使用 `M_inv*q + dt*mu`。后续 BE2 residual 需要在 ChatGPT 审查后固定使用哪一种代数形式，避免符号/预乘约定混用。
7. `projection2_qepsilon` 的 region_id 依赖特征值输入的前两个分量顺序。MATLAB 投影前必须确定特征值排序策略，并在测试中覆盖 7 个区域。

## 5. 运行的测试命令

Round 00 只读调研，未运行 MATLAB 数值测试。

执行过的只读/检查命令包括：

- `rg --files ...`
- `find ...`
- `sed -n ...`
- `rg -n ...`
- `unzip -l reference_Projection_method.zip`
- `wc -l ...`

另执行 `git status --short` 检查版本状态，但当前目录不是 Git 仓库，返回 `fatal: not a git repository`。

## 6. 测试结果

未运行功能测试；Round 00 不修改代码、不要求数值测试。

当前结构检查结果：

- `be2_periodic/` 先前存在但为空。
- `reference_Projection_method.zip` 已有同名解压目录 `reference_Projection_method/`，其中包含指导文件要求检查的 C++ 源码。
- 根目录未发现 `main(2).tex`，仅发现 `main.tex`。

## 7. 数值诊断

- Radau rule diagnostics: 未运行。已确认 C++ `gauss_radau_right_rule(m)` 生成右端点 Radau，`s(end)=1`，默认 `N_integral=5`。
- Q_epsilon projection diagnostics: 未运行。已确认 C++ `projection2_qepsilon(...)` 有 7 个 region，默认 `epsilon_projection=1e-5`，`assemble_mobility_legendre(...)` 汇总 `projection_count`。
- Fourier derivative errors: 未运行。Round 01 需要新增周期 Fourier 算子测试。
- Poisson errors: 未运行。Round 01 需要新增周期 Poisson 测试。
- Projection div before/after: 未运行。Round 01 需要新增二阶压力投影测试。
- Residual norms, if applicable: 不适用。Round 00 不实现 residual。

## 8. 是否修改了禁止修改的文件

没有修改 `matlab/` 下任何文件。

没有修改 `main.tex`。

没有修改 `reference_Projection_method.zip` 或 `reference_Projection_method/` 下任何文件。

本轮唯一写入是指定报告 `be2_periodic/reports/codex_report_round_00.md`。

## 9. 不确定问题

见 4.9。最需要先确认的是：

- `main(2).tex` 是否实际应为当前的 `main.tex`；
- Round 01 的二阶压力投影压力变量是否严格按指导文件 `phi=(p^{n+1}-p^n)/2`；
- 后续 chemistry/residual 是先支持 `c24=0` smoke，还是从一开始按 MATLAB 一阶完整 `c24` 公式迁移。

## 10. 下一轮建议

Round 01 建议只做基础项目骨架和可独立验证的基础工具：

1. 建立 `be2_periodic/startup_be2.m`、`run_all_tests_be2.m` 和 `src/`、`tests/`、`docs/` 子目录。
2. 先实现状态打包、Q 五分量映射、周期 Fourier 导数/Poisson、右 Gauss-Radau、Q_epsilon 投影、二阶压力投影。
3. 对每个基础模块写硬断言测试，尤其是：
   - `q -> Q -> q` 舍入误差；
   - Radau 对 0 到 `2*nq-2` 次多项式精确且包含 `s=1`；
   - Fourier 导数/Poisson 接近机器精度；
   - `projection2_qepsilon` 覆盖 7 个 region；
   - 压力投影后周期散度显著下降。
4. Round 01 不写二阶 residual，不写 Newton-GMRES，不处理 Dirichlet/LGL 二阶迁移。
