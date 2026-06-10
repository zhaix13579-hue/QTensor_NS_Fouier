# Codex 指导文件：二阶周期边界 Q-tensor / Beris–Edwards MATLAB 原型

> 适用场景：用户会创建一个全新的 `be2_periodic/` 文件夹，Codex 负责在该文件夹中实现代码与测试；ChatGPT 负责数学设计、审查和下一轮任务决策。
>
> 重要背景：当前仓库中应包含：
>
> - `matlab/`：现有一阶 MATLAB 代码，作为参考和依赖，第一阶段不要修改。
> - `main(2).tex`：二阶格式的数学文档。
> - `reference_Projection_method.zip`：C++ 参考代码，其中包含二阶外插 `Qbar` 的物理可容许投影、右 Gauss-Radau 积分、Newton 物理区域线搜索等关键机制。
> - `be2_periodic/`：即将新建的二阶周期格式 MATLAB 原型项目。

---

## 0. Codex 的角色定位

Codex 是代码执行者，不是数学格式设计者。

Codex 需要完成：

1. 阅读现有代码结构；
2. 在 `be2_periodic/` 中新增 MATLAB 代码；
3. 写单元测试和 smoke test；
4. 运行测试；
5. 输出每轮报告；
6. 遇到数学不明确的地方停止并报告，不要自行发明格式。

Codex 不应做：

1. 不要直接重构原 `matlab/` 一阶项目；
2. 不要把当前一阶格式改坏；
3. 不要把解析 JVP 改成有限差分；
4. 不要实现算子分裂；
5. 不要第一阶段就处理 Dirichlet/LGL；
6. 不要把 Q 的五分量排列改成另一套定义。

---

## 1. 总体目标

第一阶段构造一个独立的 MATLAB 二阶原型：

```text
周期边界 + Fourier 谱方法 + 二阶时间格式 + 右 Gauss-Radau 化学势积分 + Q_epsilon 物理投影 + 二阶压力投影
```

第一阶段不做：

```text
Dirichlet/LGL 二阶格式
算子分裂
C++ 重写
大规模性能优化
完整生产级 Newton-GMRES
```

目标不是一次性写出最终科研生产代码，而是按模块推进：

```text
基础工具 → Q 物理投影 → Radau 积分 → 周期投影 → residual smoke → solver → 解析 JVP → 时间二阶收敛 → 性能优化 → Dirichlet/LGL 迁移
```

---

## 2. 推荐目录结构

请在项目根目录下创建：

```text
be2_periodic/
  README.md
  startup_be2.m
  run_all_tests_be2.m

  docs/
    FORMULA_SPEC.md
    TEST_PROTOCOL.md
    Q_ADMISSIBILITY_SPEC.md
    CODEX_TASKS.md
    IMPLEMENTATION_NOTES.md

  reference/
    main_second_order.tex
    reference_Projection_method.zip
    projection_method_notes.md
    dependency_map.md

  src/
    config/
      BE2_default_params.m
      BE2_default_options.m

    state/
      BE2_pack_state.m
      BE2_unpack_state.m
      BE2_q5_to_Qmat.m
      BE2_Qmat_to_q5.m
      BE2_make_initial_state_periodic.m
      BE2_state_norms.m

    ops/
      BE2_periodic_operators.m
      BE2_periodic_derivatives.m
      BE2_periodic_poisson_solve.m
      BE2_periodic_divergence.m
      BE2_periodic_gradient.m
      BE2_periodic_laplacian.m

    quadrature/
      BE2_radau01_rule.m
      BE2_Iplus_radau_periodic.m
      BE2_Iplus_radau_periodic_jvp.m

    admissibility/
      BE2_qepsilon_constants.m
      BE2_project_lambda_qepsilon.m
      BE2_project_Qmat_qepsilon.m
      BE2_project_Qfield_qepsilon.m
      BE2_quasi_entropy2_flag.m
      BE2_newton_physical_line_search.m

    closure/
      BE2_closure_from_qbar_periodic.m

    chemistry/
      BE2_mu_plus.m
      BE2_mu_minus.m
      BE2_Dmu_plus_jvp.m

    projection/
      BE2_project_velocity_second_order.m

    residual/
      BE2_residual_second_order_periodic.m
      BE2_jvp_second_order_periodic.m

    solver/
      BE2_step1_startup_periodic.m
      BE2_step2_periodic.m
      BE2_picard_step_periodic.m
      BE2_newton_gmres_periodic.m

    diagnostics/
      BE2_compute_divergence_error.m
      BE2_check_naninf.m
      BE2_temporal_error.m
      BE2_compute_energy_periodic.m

    io/
      BE2_make_output_dir.m
      BE2_save_run_summary.m

  examples/
    demo_periodic_smoke.m
    demo_temporal_convergence.m

  tests/
    test_BE2_state_pack_unpack.m
    test_BE2_radau01_rule.m
    test_BE2_periodic_derivatives.m
    test_BE2_periodic_poisson_solve.m
    test_BE2_projection_second_order.m
    test_BE2_project_lambda_qepsilon.m
    test_BE2_project_Qfield_qepsilon.m
    test_BE2_projection_preserves_second_order.m
    test_BE2_Iplus_radau.m
    test_BE2_residual_smoke.m
    test_BE2_step2_smoke.m
    test_BE2_temporal_convergence.m

  reports/
    codex_report_round_00.md
    codex_report_round_01.md

  output/
    README.md
```

第一轮可以只创建其中基础模块，不必一次性写完全部 residual 和 solver。

---

## 3. 启动脚本规范

`startup_be2.m` 应放在 `be2_periodic/` 根目录下。

它负责添加路径：

```matlab
function startup_be2()
    root = fileparts(mfilename('fullpath'));
    addpath(genpath(fullfile(root, 'src')));
    addpath(genpath(fullfile(root, 'tests')));
    addpath(genpath(fullfile(root, 'examples')));

    old_matlab = fullfile(root, '..', 'matlab');
    if exist(old_matlab, 'dir')
        addpath(genpath(old_matlab));
    end
end
```

如果实际一阶 MATLAB 文件夹名不是 `matlab/`，只允许修改此处路径，不要复制大量旧代码进 `be2_periodic/`。

---

## 4. 核心变量约定

未知量继续采用现有一阶代码的五个 Q 分量和三个速度分量：

```text
q1, q2, q3, q4, q5, v1, v2, v3
```

五分量到 Q 张量的映射必须和 C++ 参考代码一致：

```matlab
Q = [ 2/3*q1,       1/2*q3,          1/2*q4;
      1/2*q3,       q2 - 1/3*q1,     1/2*q5;
      1/2*q4,       1/2*q5,         -q2 - 1/3*q1 ];
```

对应的反变换为：

```matlab
q1 = 3/2 * Q11;
q2 = Q22 + 1/3*q1;
q3 = 2*Q12;
q4 = 2*Q13;
q5 = 2*Q23;
```

实现文件：

```text
src/state/BE2_q5_to_Qmat.m
src/state/BE2_Qmat_to_q5.m
```

必须写测试：

```text
tests/test_BE2_state_pack_unpack.m
```

测试要求：

1. 随机五分量 `q` 经 `q -> Q -> q` 后误差为舍入误差；
2. `Q` 必须对称；
3. `trace(Q)` 必须为 0；
4. 批量场和单点函数都要测试。

---

## 5. 二阶时间格式规范

从 `n >= 1` 开始使用二阶格式。第一步 `n=0 -> 1` 可使用现有一阶格式或一个专门的周期一阶启动步。

定义：

```text
bar_Q = (3*Q^n - Q^{n-1}) / 2
bar_v = (3*v^n - v^{n-1}) / 2

tilde_Q_half = (Q^{n+1} + Q^n) / 2
tilde_v_half = (tilde_v^{n+1} + v^n) / 2
```

注意：`tilde_v^{n+1}` 是临时速度，经过压力投影后得到 `v^{n+1}`。

推荐单步流程：

```text
输入：q_prev, q_cur, v_prev, v_cur, p_cur, dt, params, opts, ops

1. 计算 qbar = 1.5*q_cur - 0.5*q_prev
2. 计算 vbar = 1.5*v_cur - 0.5*v_prev
3. 对 qbar 做 Q_epsilon 投影，仅用于 closure/mobility/M4 装配
4. 用 qbar_proj 构造 closure tensors: M, M_inv, N, M4
5. 构造 I_plus(Q_new,Q_cur)，积分使用右 Gauss-Radau，必须包含 s=1
6. 构造 coupled residual for (q_new, v_tilde_new)
7. 第一版可用 Picard/lagged solver 做 smoke test
8. 后续正式版必须用 Newton-GMRES + 解析 JVP
9. 对 v_tilde_new 做二阶压力投影，得到 v_new, p_new
10. 输出 q_new, v_new, p_new, diagnostics
```

---

## 6. Q 外插物理可容许投影：必须参考 C++ `projection2_qepsilon`

### 6.1 背景

二阶外插

```text
qbar = 1.5*q_cur - 0.5*q_prev
```

可能离开物理可容许区域，导致四阶闭包、BFGS、mobility 和熵函数失败。

用户上传的 C++ 参考代码中，关键机制在：

```text
reference_Projection_method/src/mobility.cpp
  projection2_qepsilon(...)
  assemble_mobility_legendre(...)

reference_Projection_method/src/timestepper.cpp
  qbar = 1.5*qcur - 0.5*qprev
  newton_physical_line_search(...)

reference_Projection_method/src/quadrature.cpp
  gauss_radau_right_rule(...)
```

请 Codex 参考这些函数的思想和公式。

### 6.2 投影区域

对每个网格点的 Q 张量做特征分解。设三个特征值为

```text
lambda1, lambda2, lambda3,    lambda1 + lambda2 + lambda3 = 0
```

投影到：

```text
Q_epsilon = {
  lambda_i >= -1/3 + epsilon,
  lambda_i <=  2/3 - 2*epsilon,
  sum_i lambda_i = 0
}
```

C++ 默认：

```text
epsilon_projection = 1e-5
```

### 6.3 不允许的错误做法

禁止：

```text
直接 clip q1,...,q5
直接 clip Q 的矩阵元素
忽略 trace-free 约束
投影后不记录诊断
把 qbar 永久替换到所有方程中且不可配置
```

正确做法：

```text
每个网格点：qbar -> Qmat -> eig(Qmat) -> eigenvalue projection -> Qproj -> qbar_proj
```

### 6.4 `projection2_qepsilon` 的 MATLAB 翻译规范

新增：

```text
src/admissibility/BE2_project_lambda_qepsilon.m
```

输入：

```matlab
lambda_in   % 3x1 eigenvalues
epsilon     % scalar in (0,1/3)
```

输出：

```matlab
lambda_proj % 3x1 projected eigenvalues
info        % struct with projected, region_id, correction_inf
```

核心逻辑必须严格翻译 C++ 分区公式：

```matlab
function [lambda_proj, info] = BE2_project_lambda_qepsilon(lambda_in, epsilon)
    if epsilon <= 0 || epsilon >= 1/3
        error('epsilon must lie in (0,1/3).');
    end

    l = lambda_in(:);
    l = l - mean(l);

    bar1 = l(1);
    bar2 = l(2);

    L = -1/3 + epsilon;
    U =  2/3 - 2*epsilon;
    Smax = 1/3 - epsilon;
    C_low = -1 + 3*epsilon;
    C_high = 1 - 3*epsilon;
    tol = 100*eps*max(1, norm(l, inf));

    if bar1 >= L-tol && bar2 >= L-tol && bar1+bar2 <= Smax+tol
        lambda1 = bar1;
        lambda2 = bar2;
        region_id = 1;

    elseif C_low-tol <= 2*bar1+bar2 && 2*bar1+bar2 <= C_high+tol && bar2 <= L+tol
        lambda1 = bar1 + 0.5*bar2 + 1/6 - 0.5*epsilon;
        lambda2 = L;
        region_id = 2;

    elseif C_low-tol <= bar1+2*bar2 && bar1+2*bar2 <= C_high+tol && bar1 <= L+tol
        lambda1 = L;
        lambda2 = 0.5*bar1 + bar2 + 1/6 - 0.5*epsilon;
        region_id = 3;

    elseif bar1+bar2 >= Smax-tol && C_low-tol <= bar1-bar2 && bar1-bar2 <= C_high+tol
        lambda1 = 0.5*(bar1-bar2) + 1/6 - 0.5*epsilon;
        lambda2 = -0.5*(bar1-bar2) + 1/6 - 0.5*epsilon;
        region_id = 4;

    elseif bar1+2*bar2 >= C_high-tol && bar1-bar2 <= C_low+tol
        lambda1 = L;
        lambda2 = U;
        region_id = 5;

    elseif bar1+2*bar2 <= C_low+tol && 2*bar1+bar2 <= C_low+tol
        lambda1 = L;
        lambda2 = L;
        region_id = 6;

    elseif 2*bar1+bar2 >= C_high-tol && bar1-bar2 >= C_high-tol
        lambda1 = U;
        lambda2 = L;
        region_id = 7;

    else
        error('Projection2Qepsilon: uncovered case.');
    end

    lambda_proj = [lambda1; lambda2; -lambda1-lambda2];
    info.projected = norm(lambda_proj - l, inf) > 1e-12;
    info.region_id = region_id;
    info.correction_inf = norm(lambda_proj - l, inf);
end
```

### 6.5 Q 矩阵和 Q 场投影

新增：

```text
src/admissibility/BE2_project_Qmat_qepsilon.m
src/admissibility/BE2_project_Qfield_qepsilon.m
```

每个点流程：

```text
1. Q = BE2_q5_to_Qmat(q)
2. Q = 0.5*(Q+Q')
3. Q = Q - trace(Q)/3*eye(3)
4. [V,D] = eig(Q)
5. lambda = diag(D)
6. sort eigenvalues and eigenvectors consistently
7. lambda_proj = BE2_project_lambda_qepsilon(lambda, epsilon)
8. Qproj = V*diag(lambda_proj)*V'
9. symmetrize and trace-correct Qproj
10. qproj = BE2_Qmat_to_q5(Qproj)
```

输出诊断：

```matlab
proj_info.projection_count
proj_info.max_correction_inf
proj_info.mean_correction_inf
proj_info.region_counts
proj_info.epsilon_projection
```

### 6.6 投影如何进入二阶格式

C++ 参考做法不是把 `qbar` 全部粗暴改掉，而是在 closure/mobility/M4 装配时对每个点进行 eigenvalue 投影。

MATLAB 中建议：

```matlab
qbar = 1.5*q_cur - 0.5*q_prev;
[qbar_proj, proj_info] = BE2_project_Qfield_qepsilon(qbar, opts.epsilon_projection);
closure = BE2_closure_from_qbar_periodic(qbar_proj, params, opts);
```

默认策略：

```text
用于 closure / mobility / M4 的 bar_Q：用 qbar_proj
用于 grad(bar_Q)：先用原始 qbar
用于 mu_minus(bar_Q)：先用原始 qbar
```

如果后续发现 `mu_minus(qbar)` 在外插越界时也不稳定，再添加选项：

```matlab
opts.use_projected_qbar_everywhere = false;
```

第一阶段默认不要开启。

### 6.7 Newton 物理区域 line search

后续 Newton-GMRES 版本必须实现：

```text
src/admissibility/BE2_newton_physical_line_search.m
```

参考 C++：

```text
alpha = 1
while true:
    q_trial = q - alpha*w
    if quasi_entropy2_flag(q_trial): accept
    else alpha = alpha/2
    if alpha < 1e-12: fail
```

注意：

```text
qbar 的 Q_epsilon 投影：保证 closure/mobility 可计算
Newton physical line search：保证 Q^{n+1} 自身可行
```

这是两件事，都需要保留。

---

## 7. 右 Gauss-Radau 积分规范

用户要求：化学势积分使用 Gauss 配点法，但必须包含 `s=1`。

因此不能使用普通 Gauss-Legendre。必须使用右端点 Gauss-Radau on `[0,1]`。

新增：

```text
src/quadrature/BE2_radau01_rule.m
```

接口：

```matlab
[s, w] = BE2_radau01_rule(nq)
```

要求：

```text
s(end) = 1
sum(w) = 1
所有 s 在 [0,1]
所有 w > 0
对多项式 1,s,...,s^(2*nq-2) 精确
```

至少支持：

```text
nq = 1, 2, 3, 5
```

二点规则：

```text
s = [1/3, 1]
w = [3/4, 1/4]
```

三点规则：

```text
s = [(4-sqrt(6))/10, (4+sqrt(6))/10, 1]
w = [4/9 - sqrt(6)/36, 4/9 + sqrt(6)/36, 1/9]
```

C++ 参考中默认：

```text
N_integral = 5
```

所以 MATLAB 默认建议：

```matlab
opts.radau_nq = 5;
```

实现方式可以是：

1. 对 `nq=1,2,3` 直接硬编码；
2. 对 `nq>=4` 参考 C++：在 `[-1,1]` 上求 `P_n(x)-P_{n-1}(x)` 的根，其中 `x=1` 是右端点；再把节点映射到 `[0,1]`；权重用 Lagrange 基函数积分或 moment/Vandermonde 系统求出。

测试：

```text
tests/test_BE2_radau01_rule.m
```

必须检查：

```text
s(end) == 1
sum(w) == 1
integral s^k exact for k=0,...,2*nq-2
```

---

## 8. 积分化学势 `I_plus`

目标：

```text
I_plus(Q_new,Q_old) = ∫_0^1 mu_plus(s Q_new + (1-s) Q_old) ds
```

Radau 离散：

```text
I_plus ≈ sum_r w_r * mu_plus(Q_r)
Q_r = s_r*Q_new + (1-s_r)*Q_old
```

新增：

```text
src/quadrature/BE2_Iplus_radau_periodic.m
src/quadrature/BE2_Iplus_radau_periodic_jvp.m
```

接口建议：

```matlab
[Iplus, aux] = BE2_Iplus_radau_periodic(q_new, q_old, params, opts);
DIplus_h = BE2_Iplus_radau_periodic_jvp(h, aux, params, opts);
```

解析 JVP：

```text
D I_plus[h] = sum_r w_r*s_r*Dmu_plus(Q_r)[h]
```

有限差分只允许出现在测试中用于验证解析 JVP，不允许作为 GMRES matvec 的正式实现。

---

## 9. 周期 Fourier 空间离散

第一阶段采用周期边界 Fourier 谱方法，方便验证时间二阶精度。

新增：

```text
src/ops/BE2_periodic_operators.m
src/ops/BE2_periodic_derivatives.m
src/ops/BE2_periodic_poisson_solve.m
src/ops/BE2_periodic_divergence.m
src/ops/BE2_periodic_gradient.m
src/ops/BE2_periodic_laplacian.m
```

周期网格不能重复 endpoint：

```matlab
x = (0:Nx-1) * Lx/Nx;
y = (0:Ny-1) * Ly/Ny;
```

Fourier 导数：

```matlab
dx_f  = real(ifft2(1i*KX .* fft2(f)));
dy_f  = real(ifft2(1i*KY .* fft2(f)));
lap_f = real(ifft2(-K2 .* fft2(f)));
```

Poisson 解：

```text
Delta phi = rhs
```

对应 Fourier 空间：

```text
-k^2 * phi_hat = rhs_hat
phi_hat = -rhs_hat / k^2
phi_hat(1,1) = 0
```

测试：

```text
test_BE2_periodic_derivatives.m
test_BE2_periodic_poisson_solve.m
```

用解析函数：

```text
f(x,y) = sin(2x)cos(3y)
```

检查 `dx`, `dy`, `lap`, Poisson 均达到接近机器精度的小误差。

---

## 10. 二阶压力投影

采用与 TeX 兼容的 CN pressure correction。

临时速度方程得到 `tilde_v^{n+1}` 后，令：

```text
phi = (p^{n+1}-p^n)/2
```

周期边界下求解：

```text
Delta phi = rho_s/dt * div(tilde_v^{n+1})
```

然后：

```text
v^{n+1} = tilde_v^{n+1} - dt/rho_s * grad(phi)
p^{n+1} = p^n + 2*phi
```

压力零均值：Poisson 零频模设为 0。

新增：

```text
src/projection/BE2_project_velocity_second_order.m
```

接口建议：

```matlab
[v_new, p_new, proj_diag] = BE2_project_velocity_second_order(v_tilde, p_old, ops, params, dt)
```

`proj_diag` 至少包含：

```text
div_before_norm
div_after_norm
pressure_mean
poisson_residual_norm
```

测试：

```text
tests/test_BE2_projection_second_order.m
```

要求：

```text
投影后 div(v_new) 接近 0
p_new 均值为 0 或与约定一致
对已经 divergence-free 的速度，投影修正接近 0
```

---

## 11. 二阶 residual 的构造原则

当前阶段不要做算子分裂。目标是构造一个 coupled nonlinear residual for `(q_new, v_tilde_new)`。

分量展开遵循一阶格式规律。不要重新定义张量基底。

### 11.1 Q 方程 residual

根据用户确认，使用 TeX 中算子分裂前面的直接二阶格式。

结构为：

```text
Q^{n+1}
 + dt/2 * tilde_v^{n+1} · grad(bar_Q)
 + dt * bar_M · I_plus
 - c*dt/2 * kappa(tilde_v^{n+1})^T · bar_N
=
Q^n
 - dt/2 * v^n · grad(bar_Q)
 + dt * bar_M · mu_minus(bar_Q)
 + c*dt/2 * kappa(v^n)^T · bar_N
```

实现时以五分量形式展开，且必须参考一阶代码中相同张量作用的展开规则。

### 11.2 Momentum residual

临时速度未知量为 `tilde_v^{n+1}`。

结构为：

```text
rho_s * tilde_v^{n+1}
 + dt*rho_s/2 * bar_v · grad(tilde_v^{n+1})
 - c*dt * div(bar_N · I_plus)
 - eta*dt * div(kappa(tilde_v^{n+1}) + kappa(tilde_v^{n+1})^T)
 - c*zeta*I22*dt/(2*m0) * div(kappa(tilde_v^{n+1})^T · bar_M4)
 - dt * grad(bar_Q) · I_plus
=
rho_s*v^n
 - rho_s*dt/2 * bar_v · grad(v^n)
 - dt*grad(p^n)
 - c*dt * div(bar_N · mu_minus(bar_Q))
 + eta*dt * div(kappa(v^n)+kappa(v^n)^T)
 + c*zeta*I22*dt/(2*m0) * div(kappa(v^n)^T · bar_M4)
 - dt * grad(bar_Q) · mu_minus(bar_Q)
```

如果 Codex 发现 TeX 与现有一阶代码符号不一致，必须停止并报告，不得自行改号。

---

## 12. Solver 计划

### 12.1 第一个可运行版本：Picard / lagged solver

为了 smoke test，允许先实现一个标明为非最终版的 Picard 或 lagged solver：

```text
src/solver/BE2_picard_step_periodic.m
```

限制：

```text
只能用于 smoke test
不能声称为最终 Newton-GMRES
必须在报告中标明近似处理
```

### 12.2 正式版本：Newton-GMRES + 解析 JVP

后续新增：

```text
src/residual/BE2_jvp_second_order_periodic.m
src/solver/BE2_newton_gmres_periodic.m
```

要求：

```text
GMRES matvec 必须调用解析 JVP
不允许使用 finite difference JVP 作为正式 matvec
有限差分只能在 tests/test_BE2_jvp.m 中验证解析 JVP
```

Newton 更新必须配合：

```text
BE2_newton_physical_line_search.m
```

---

## 13. 配置文件

新增：

```text
src/config/BE2_default_params.m
src/config/BE2_default_options.m
```

`params` 放物理参数，如：

```text
rho_s, eta, c, zeta, I22, m0, c02, c21, c22, c24, ...
```

`opts` 放数值选项，如：

```matlab
opts.Nx = 16;
opts.Ny = 16;
opts.Lx = 2*pi;
opts.Ly = 2*pi;
opts.dt = 1e-3;
opts.nsteps = 5;
opts.radau_nq = 5;
opts.epsilon_projection = 1e-5;
opts.projection_mode = "cn_pressure_correction";
opts.solver_type = "picard";
opts.use_projected_qbar_everywhere = false;
opts.print_stride = 1;
opts.save_stride = 0;
```

默认配置必须轻量，不能默认写大量 `.mat` 文件。

---

## 14. 测试协议

### 14.1 第一批基础测试

必须第一轮完成：

```text
test_BE2_state_pack_unpack.m
test_BE2_radau01_rule.m
test_BE2_periodic_derivatives.m
test_BE2_periodic_poisson_solve.m
test_BE2_projection_second_order.m
test_BE2_project_lambda_qepsilon.m
test_BE2_project_Qfield_qepsilon.m
```

### 14.2 Q_epsilon 投影测试

`test_BE2_project_lambda_qepsilon.m` 必须覆盖：

```text
region 1: already feasible
region 2: lambda2 below lower bound
region 3: lambda1 below lower bound
region 4: sum too large
region 5: vertex (L,U)
region 6: vertex (L,L)
region 7: vertex (U,L)
```

每个测试检查：

```text
sum(lambda_proj) = 0
lambda_i >= -1/3+epsilon
lambda_i <= 2/3-2epsilon
region_id 正确
投影距离有限
```

`test_BE2_project_Qfield_qepsilon.m` 检查：

```text
Qproj symmetric
trace(Qproj) = 0
eigenvalues in Q_epsilon
projection_count 正确
region_counts 正确
```

`test_BE2_projection_preserves_second_order.m` 设计一个平滑序列，使 `qbar` 只轻微越界或完全不越界，记录投影修正随 dt 缩小的趋势。若真实解远离边界，投影应为恒等或修正接近机器误差。

### 14.3 Radau 测试

`test_BE2_radau01_rule.m` 检查：

```text
s(end)=1
sum(w)=1
w > 0
s sorted
poly degree 0,...,2*nq-2 exact
nq = 1,2,3,5
```

### 14.4 周期算子测试

`test_BE2_periodic_derivatives.m`：

```text
f = sin(2x).*cos(3y)
检查 dx, dy, lap
```

`test_BE2_periodic_poisson_solve.m`：

```text
phi_exact = sin(2x).*cos(3y)
rhs = lap(phi_exact)
解 Delta phi = rhs
检查 phi - mean(phi) 误差
```

### 14.5 压力投影测试

`test_BE2_projection_second_order.m`：

```text
随机或解析临时速度 v_tilde
投影后 div(v_new) 大幅下降
pressure mean = 0
已 divergence-free 速度不被明显改变
```

### 14.6 后续 residual 和时间二阶测试

后续必须新增：

```text
test_BE2_residual_smoke.m
test_BE2_step2_smoke.m
test_BE2_temporal_convergence.m
```

时间收敛测试：

```text
固定空间分辨率，取 dt, dt/2, dt/4
用最细时间步作为 reference
比较 Q 和 v 的 L2 误差
observed order 应接近 2
```

---

## 15. 每轮 Codex 工作流

每轮必须遵循：

```text
小任务 → 小测试 → 报告 → 等待审查 → 下一轮
```

不要一次性实现完整二阶格式。

### Round 00：只读代码，不修改

目标：理解现有 MATLAB 一阶项目、TeX 和 C++ 参考。

输出：

```text
reports/codex_report_round_00.md
```

报告回答：

```text
1. 当前一阶 MATLAB 主入口是什么？
2. 当前单步函数是什么？
3. 残差、Jacobian/JVP、closure 函数在哪里？
4. q1,...,q5 的排列在哪里定义？
5. 哪些函数可复用？
6. 哪些函数只适合 Dirichlet/LGL？
7. C++ reference_Projection_method 中哪些函数需要翻译？
8. 建议第一轮新增哪些文件？
```

### Round 01：创建基础项目骨架 + 基础工具

允许新增：

```text
startup_be2.m
run_all_tests_be2.m
docs/*.md
src/config/*.m
src/state/*.m
src/ops/*.m
src/quadrature/BE2_radau01_rule.m
src/admissibility/BE2_project_lambda_qepsilon.m
src/admissibility/BE2_project_Qmat_qepsilon.m
src/admissibility/BE2_project_Qfield_qepsilon.m
src/projection/BE2_project_velocity_second_order.m
tests/test_BE2_*.m
```

不允许写二阶 residual。

必须运行基础测试。

### Round 02：Radau I_plus + chemistry wrappers

新增：

```text
BE2_mu_plus.m
BE2_mu_minus.m
BE2_Dmu_plus_jvp.m
BE2_Iplus_radau_periodic.m
BE2_Iplus_radau_periodic_jvp.m
test_BE2_Iplus_radau.m
```

### Round 03：二阶 residual smoke

新增：

```text
BE2_residual_second_order_periodic.m
BE2_step2_periodic.m
BE2_picard_step_periodic.m
run_periodic_second_order_case.m
test_BE2_residual_smoke.m
test_BE2_step2_smoke.m
```

### Round 04：解析 JVP + Newton-GMRES

新增：

```text
BE2_jvp_second_order_periodic.m
BE2_newton_gmres_periodic.m
BE2_newton_physical_line_search.m
test_BE2_jvp_second_order.m
```

### Round 05：时间二阶验证

新增：

```text
test_BE2_temporal_convergence.m
demo_temporal_convergence.m
```

---

## 16. 报告模板

每轮结束必须生成：

```text
reports/codex_report_round_XX.md
```

内容：

```markdown
# Codex Report Round XX

## 1. 本轮目标

## 2. 修改文件列表

## 3. 新增文件列表

## 4. 关键实现说明

## 5. 运行的测试命令

## 6. 测试结果

## 7. 数值诊断
- Radau rule diagnostics:
- Q_epsilon projection diagnostics:
- Fourier derivative errors:
- Poisson errors:
- Projection div before/after:
- Residual norms, if applicable:

## 8. 是否修改了禁止修改的文件
必须写明：没有修改 `../matlab/`，或者列出所有修改并解释原因。

## 9. 不确定问题

## 10. 下一轮建议
```

---

## 17. 运行测试入口

`run_all_tests_be2.m` 应运行 `tests/` 下所有 `test_BE2_*.m`。

可以先用简单脚本：

```matlab
function run_all_tests_be2()
    startup_be2();
    root = fileparts(mfilename('fullpath'));
    test_dir = fullfile(root, 'tests');
    files = dir(fullfile(test_dir, 'test_BE2_*.m'));
    for k = 1:numel(files)
        name = erase(files(k).name, '.m');
        fprintf('Running %s ...\n', name);
        feval(name);
    end
    fprintf('All BE2 tests finished.\n');
end
```

每个测试文件失败时必须 `error(...)`，不能只 `fprintf`。

---

## 18. 性能和 I/O 原则

当前目标是数学正确，不是大规模性能。

但 Codex 不得引入明显拖慢行为：

```text
不要默认每步 save .mat
不要默认保存大 closure blocks
不要每步写图片
不要每步做昂贵 eig 诊断，除非是 Q_epsilon 投影所必需
不要大量复制旧代码
不要默认开 parpool
```

诊断应轻量并可控：

```matlab
opts.print_stride
opts.save_stride
opts.enable_heavy_diagnostics
```

---

## 19. 禁止事项总表

绝对禁止：

```text
1. 禁止修改现有一阶 Dirichlet/LGL 数学格式。
2. 禁止把解析 Jacobi_G_legendre 改成有限差分。
3. 禁止在正式 GMRES matvec 中使用有限差分 JVP。
4. 禁止做算子分裂。
5. 禁止第一阶段实现 Dirichlet/LGL 二阶边界处理。
6. 禁止普通 Gauss-Legendre 替代右 Gauss-Radau，因为它不包含 s=1。
7. 禁止直接 clip q1,...,q5 来处理 Q 物理约束。
8. 禁止改变 q1,...,q5 的变量排列和 Q 映射。
9. 禁止不写测试就提交代码。
10. 禁止失败后继续大规模猜测式修改。
```

---

## 20. 给 Codex 的第一条任务指令

可直接复制以下内容给 Codex：

```text
请阅读本文件 `CODEX_BE2_PERIODIC_GUIDANCE.md`，并执行 Round 00。

Round 00 要求：只读代码，不允许修改任何文件。

请阅读：
- `matlab/` 当前一阶 MATLAB 项目；
- `main(2).tex` 二阶格式文档；
- `reference_Projection_method.zip` C++ 参考代码，重点看：
  - src/mobility.cpp 中 projection2_qepsilon 和 assemble_mobility_legendre；
  - src/timestepper.cpp 中 qbar = 1.5*qcur - 0.5*qprev 和 newton_physical_line_search；
  - src/quadrature.cpp 中 gauss_radau_right_rule；
  - include/types.hpp 中参数默认值。

请生成 `be2_periodic/reports/codex_report_round_00.md`。

报告必须回答：
1. 当前一阶 MATLAB 主入口是什么？
2. 当前一阶单步函数是什么？
3. 残差、Jacobian/JVP、closure 函数在哪里？
4. q1,...,q5 的排列和 Q 张量映射在哪里定义？
5. 现有 MATLAB 中哪些函数可复用到周期二阶版本？
6. 哪些函数只适合 Dirichlet/LGL，不能直接复用？
7. C++ reference_Projection_method 中哪些函数需要翻译成 MATLAB？
8. 你建议 Round 01 新增哪些文件？
9. 你发现哪些数学细节仍不明确，需要用户或 ChatGPT 决策？

注意：本轮只读，不要修改代码。
```

---

## 21. Round 01 任务指令草案

Round 00 审查通过后，再给 Codex：

```text
请执行 Round 01：创建 be2_periodic 基础项目骨架和基础工具。

允许新增文件：
- startup_be2.m
- run_all_tests_be2.m
- docs/FORMULA_SPEC.md
- docs/TEST_PROTOCOL.md
- docs/Q_ADMISSIBILITY_SPEC.md
- src/config/BE2_default_params.m
- src/config/BE2_default_options.m
- src/state/BE2_q5_to_Qmat.m
- src/state/BE2_Qmat_to_q5.m
- src/state/BE2_pack_state.m
- src/state/BE2_unpack_state.m
- src/ops/BE2_periodic_operators.m
- src/ops/BE2_periodic_derivatives.m
- src/ops/BE2_periodic_poisson_solve.m
- src/ops/BE2_periodic_divergence.m
- src/ops/BE2_periodic_gradient.m
- src/ops/BE2_periodic_laplacian.m
- src/quadrature/BE2_radau01_rule.m
- src/admissibility/BE2_project_lambda_qepsilon.m
- src/admissibility/BE2_project_Qmat_qepsilon.m
- src/admissibility/BE2_project_Qfield_qepsilon.m
- src/projection/BE2_project_velocity_second_order.m
- tests/test_BE2_state_pack_unpack.m
- tests/test_BE2_radau01_rule.m
- tests/test_BE2_periodic_derivatives.m
- tests/test_BE2_periodic_poisson_solve.m
- tests/test_BE2_projection_second_order.m
- tests/test_BE2_project_lambda_qepsilon.m
- tests/test_BE2_project_Qfield_qepsilon.m

禁止修改：
- ../matlab/ 下任何文件
- main(2).tex
- reference_Projection_method.zip

本轮不要实现二阶 residual，不要实现 Newton-GMRES。

必须运行：
- startup_be2
- run_all_tests_be2

完成后生成：
- reports/codex_report_round_01.md

报告必须包含每个测试的误差数值和 pass/fail。
```

---

## 22. 重要审查点

用户或 ChatGPT 审查 Codex 输出时，优先看：

```text
1. 是否修改了原 matlab/ 代码。
2. q5_to_Qmat 是否完全符合 C++ 映射。
3. Q_epsilon 投影是否在 eigenvalue 层面做，而不是 clip 分量。
4. Radau 是否真的包含 s=1。
5. Poisson 符号是否正确。
6. 压力投影后 div 是否真的下降到很小。
7. 测试是否是硬断言，而不是只打印。
8. 报告是否说清楚不确定点。
```

如其中任何一项失败，下一轮只修这一项，不要继续写 residual。

---

## 23. 最终目标判断标准

短期验收：

```text
基础工具测试全部通过
Q_epsilon 投影正确
Radau 积分正确
周期导数和 Poisson 正确
二阶压力投影正确
```

中期验收：

```text
二阶 residual smoke test 跑通
小网格 3-5 步无 NaN/Inf
投影后 div(v) 小
projection_count 和 correction 可诊断
```

长期验收：

```text
解析 JVP 接入 Newton-GMRES
时间收敛阶接近 2
能量/修正能量诊断合理
性能 profile 可接受
再迁移到 Dirichlet/LGL
```

---

## 24. 给 Codex 的一句话总原则

```text
你是执行者，不是格式发明者；每一步实现必须可测试、可回滚、可审查。先把周期二阶格式的地基打稳，再做 residual 和 solver；任何数学不明确处先报告，不要猜。
```
