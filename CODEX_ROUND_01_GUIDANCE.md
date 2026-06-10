# Codex Round 01 Guidance: Build the `be2_periodic` Foundation

## 0. Purpose of this round

This round is **not** about implementing the full second-order Beris--Edwards solver yet.

The goal is to build a clean, independent MATLAB prototype folder for the periodic second-order format:

```text
be2_periodic/
```

Round 01 must only implement and test the foundational tools:

1. project startup and test runner;
2. Q five-component state mapping;
3. periodic Fourier operators, derivatives, and Poisson solver;
4. right Gauss--Radau quadrature on `[0,1]`;
5. Q admissibility projection onto `Q_epsilon`;
6. second-order periodic pressure projection;
7. tests for all of the above.

Do **not** implement the second-order residual, JVP, Newton/GMRES, or time stepper in this round.

---

## 1. Hard constraints

### 1.1 Do not modify the old MATLAB code

The existing first-order MATLAB code in

```text
../matlab/
```

is the reference baseline. Do not edit, rename, reformat, or move files inside it.

The new code must live in:

```text
be2_periodic/
```

The old MATLAB code may be added to the MATLAB path as a dependency, but it must not be modified.

### 1.2 Do not implement advanced modules yet

In Round 01, do **not** create or implement:

```text
BE2_residual_second_order_periodic.m
BE2_jvp_second_order_periodic.m
BE2_step2_periodic.m
BE2_newton_gmres_periodic.m
```

These belong to later rounds.

### 1.3 No operator splitting

Do not implement the unfinished operator-splitting section from the TeX document.

The long-term target is the direct second-order coupled format before operator splitting.

### 1.4 No finite-difference JVP

Do not introduce finite-difference Jacobian-vector products as production code.

Finite differences may only be used later in tests to verify an analytic JVP.

Round 01 should not need any JVP.

### 1.5 Do not clip Q components

For Q admissibility, do **not** clip `q1,...,q5` directly.

Projection must be done in the eigenvalue variables of the `3 x 3` symmetric traceless Q tensor, following the C++ reference implementation `projection2_qepsilon`.

---

## 2. File-name convention for the TeX document

The task originally referred to `main(2).tex`, but the current root directory contains `main.tex`.

For this project, treat the current `main.tex` as the second-order formula document and copy it to:

```text
be2_periodic/reference/main_second_order.tex
```

Later code and documentation should refer to `be2_periodic/reference/main_second_order.tex`.

---

## 3. Required directory structure

Create the following structure:

```text
be2_periodic/
  README.md
  startup_be2.m
  run_all_tests_be2.m

  docs/
    FORMULA_SPEC.md
    TEST_PROTOCOL.md
    Q_ADMISSIBILITY_SPEC.md

  reference/
    main_second_order.tex

  src/
    config/
    state/
    ops/
    quadrature/
    admissibility/
    projection/

  tests/
  reports/
  output/
```

---

## 4. Required files

### 4.1 Project entry files

Create:

```text
be2_periodic/startup_be2.m
be2_periodic/run_all_tests_be2.m
be2_periodic/README.md
```

`startup_be2.m` must add the new project source folders to the MATLAB path. It may also add `../matlab` as a read-only dependency.

`run_all_tests_be2.m` must run all Round 01 tests and print a clear pass/fail summary.

### 4.2 Documentation files

Create:

```text
be2_periodic/docs/FORMULA_SPEC.md
be2_periodic/docs/TEST_PROTOCOL.md
be2_periodic/docs/Q_ADMISSIBILITY_SPEC.md
```

`FORMULA_SPEC.md` should record the long-term second-order format:

```text
bar_Q = (3*Q^n - Q^{n-1})/2
bar_v = (3*v^n - v^{n-1})/2
tilde_Q_half = (Q^{n+1} + Q^n)/2
tilde_v_half = (tilde_v^{n+1} + v^n)/2
```

It should also state that the first implementation is periodic/Fourier, not Dirichlet/LGL.

`Q_ADMISSIBILITY_SPEC.md` should describe the `Q_epsilon` projection and cite the C++ reference files:

```text
reference_Projection_method/src/mobility.cpp::projection2_qepsilon
reference_Projection_method/src/timestepper.cpp::newton_physical_line_search
```

### 4.3 Config files

Create:

```text
be2_periodic/src/config/BE2_default_params.m
be2_periodic/src/config/BE2_default_options.m
```

`BE2_default_params.m` should contain physical parameters such as `rho_s`, `eta`, etc. Only include parameters needed in Round 01 if full parameters are not yet needed.

`BE2_default_options.m` must include at least:

```matlab
opts.radau_nq = 5;
opts.epsilon_projection = 1e-5;
opts.projection_mode = "cn_pressure_correction";
```

### 4.4 State files

Create:

```text
be2_periodic/src/state/BE2_q5_to_Qmat.m
be2_periodic/src/state/BE2_Qmat_to_q5.m
be2_periodic/src/state/BE2_pack_state.m
be2_periodic/src/state/BE2_unpack_state.m
```

The Q mapping must exactly follow the existing MATLAB/C++ convention:

```text
Q = [ 2/3*q1,       1/2*q3,          1/2*q4;
      1/2*q3,       q2 - 1/3*q1,     1/2*q5;
      1/2*q4,       1/2*q5,         -q2 - 1/3*q1 ]
```

The inverse mapping is:

```text
q1 = 3/2 * Q11
q2 = Q22 + 1/3*q1
q3 = 2*Q12
q4 = 2*Q13
q5 = 2*Q23
```

Tests must verify:

```text
q -> Q -> q
Q = Q^T
trace(Q) = 0
```

to near machine precision.

### 4.5 Periodic Fourier operator files

Create:

```text
be2_periodic/src/ops/BE2_periodic_operators.m
be2_periodic/src/ops/BE2_periodic_derivatives.m
be2_periodic/src/ops/BE2_periodic_poisson_solve.m
be2_periodic/src/ops/BE2_periodic_divergence.m
be2_periodic/src/ops/BE2_periodic_gradient.m
be2_periodic/src/ops/BE2_periodic_laplacian.m
```

The periodic grid must not duplicate the endpoint:

```matlab
x = (0:Nx-1) * Lx/Nx;
y = (0:Ny-1) * Ly/Ny;
```

The derivative convention must be:

```matlab
dx_f  = real(ifft2(1i*KX .* fft2(f)));
dy_f  = real(ifft2(1i*KY .* fft2(f)));
lap_f = real(ifft2(-K2 .* fft2(f)));
```

The Poisson solver must solve:

```text
Delta phi = rhs
```

With this Laplacian convention, the Fourier solve is:

```matlab
phi_hat = -rhs_hat ./ K2;
phi_hat(1,1) = 0;
```

The output must have zero mean.

### 4.6 Quadrature file

Create:

```text
be2_periodic/src/quadrature/BE2_radau01_rule.m
```

The function signature should be:

```matlab
[s, w] = BE2_radau01_rule(nq)
```

Requirements:

1. `s(end) = 1` exactly or to roundoff;
2. `sum(w) = 1`;
3. all nodes lie in `[0,1]`;
4. all weights are positive;
5. the rule integrates `s^k` exactly for `k = 0,...,2*nq-2`.

At least support:

```text
nq = 1, 2, 3, 5
```

If a general Radau generator is too risky in Round 01, hard-code stable rules for `nq = 1,2,3,5`, but tests must verify the above conditions.

Important: this is **right Gauss--Radau**, not ordinary Gauss--Legendre. The endpoint `s = 1` must be included.

### 4.7 Q admissibility files

Create:

```text
be2_periodic/src/admissibility/BE2_qepsilon_constants.m
be2_periodic/src/admissibility/BE2_project_lambda_qepsilon.m
be2_periodic/src/admissibility/BE2_project_Qmat_qepsilon.m
be2_periodic/src/admissibility/BE2_project_Qfield_qepsilon.m
```

The scalar/eigenvalue projection must translate the C++ function:

```text
reference_Projection_method/src/mobility.cpp::projection2_qepsilon
```

The admissible eigenvalue region is:

```text
sum(lambda_i) = 0
lambda_i >= -1/3 + epsilon
lambda_i <=  2/3 - 2*epsilon
```

The function must first enforce trace-free eigenvalues:

```matlab
lambda = lambda(:);
lambda = lambda - mean(lambda);
```

Then project the first two variables onto the triangular region:

```text
lambda1 >= L
lambda2 >= L
lambda1 + lambda2 <= Smax
```

where:

```text
L = -1/3 + epsilon
U =  2/3 - 2*epsilon
Smax = 1/3 - epsilon
```

`BE2_project_lambda_qepsilon.m` must return:

```matlab
[lambda_proj, info] = BE2_project_lambda_qepsilon(lambda_in, epsilon)
```

where `info` contains at least:

```matlab
info.projected
info.region_id
info.correction_inf
```

`region_id` must match the seven-region structure of the C++ reference:

```text
1: already admissible
2: edge lambda2 = L
3: edge lambda1 = L
4: edge lambda1 + lambda2 = Smax
5: vertex (L,U)
6: vertex (L,L)
7: vertex (U,L)
```

`BE2_project_Qmat_qepsilon.m` must:

1. symmetrize Q;
2. remove trace;
3. compute eigenvalues/eigenvectors;
4. sort eigenvalues consistently;
5. project eigenvalues using `BE2_project_lambda_qepsilon`;
6. reconstruct Q using the same eigenvectors;
7. symmetrize and remove trace again.

`BE2_project_Qfield_qepsilon.m` must apply this pointwise to a periodic Q field and report diagnostics:

```matlab
proj_info.projection_count
proj_info.max_correction_inf
proj_info.mean_correction_inf
proj_info.region_counts
proj_info.epsilon_projection
```

### 4.8 Second-order periodic pressure projection

Create:

```text
be2_periodic/src/projection/BE2_project_velocity_second_order.m
```

Signature:

```matlab
[v_new, p_new, proj_info] = BE2_project_velocity_second_order(v_tilde, p_old, ops, params)
```

Use the CN pressure-correction convention:

```text
phi = (p_new - p_old)/2
Delta phi = rho_s/dt * div(v_tilde)
v_new = v_tilde - dt/rho_s * grad(phi)
p_new = p_old + 2*phi
```

For the 2D spatial domain with 3D velocity:

```text
div(v) = dx(v1) + dy(v2)
```

Only `v1` and `v2` are corrected by the pressure gradient. `v3` must remain unchanged.

---

## 5. Required tests

Create:

```text
be2_periodic/tests/test_BE2_state_pack_unpack.m
be2_periodic/tests/test_BE2_radau01_rule.m
be2_periodic/tests/test_BE2_periodic_derivatives.m
be2_periodic/tests/test_BE2_periodic_poisson_solve.m
be2_periodic/tests/test_BE2_projection_second_order.m
be2_periodic/tests/test_BE2_project_lambda_qepsilon.m
be2_periodic/tests/test_BE2_project_Qfield_qepsilon.m
```

All tests must be run by:

```matlab
startup_be2
run_all_tests_be2
```

---

## 6. Critical test design reminders

The following two test groups are especially important. Do not skip or weaken them.

### 6.1 Poisson sign test

The Poisson sign is easy to get wrong.

Use a known periodic solution, for example:

```text
phi(x,y) = sin(2x) cos(3y)
```

on `[0,2*pi) x [0,2*pi)`.

Then:

```text
Delta phi = -(2^2 + 3^2) phi = -13 phi
```

Set:

```text
rhs = -13 phi
```

Then solve:

```text
Delta phi_numeric = rhs
```

The solver must recover `phi` up to roundoff, after removing the mean. A sign error will recover `-phi` or otherwise fail badly.

The test must report:

```text
relative Poisson error
mean(phi_numeric)
```

Acceptance target for a smooth resolved mode should be near machine precision, e.g. `1e-11` to `1e-12` depending on grid and MATLAB roundoff.

### 6.2 Q_epsilon seven-region projection test

Do not only test random eigenvalues.

The seven-region projection must be tested by manually constructing eigenvalue pairs `(lambda1, lambda2)` that fall into each of the seven regions:

```text
1: already admissible
2: edge lambda2 = L
3: edge lambda1 = L
4: edge lambda1 + lambda2 = Smax
5: vertex (L,U)
6: vertex (L,L)
7: vertex (U,L)
```

For each case, the test must verify:

1. `sum(lambda_proj)` is approximately zero;
2. all projected eigenvalues satisfy the `Q_epsilon` lower and upper bounds;
3. `info.region_id` matches the expected region;
4. projecting an already admissible point leaves it unchanged;
5. applying projection twice is idempotent:

```text
P(P(lambda)) = P(lambda)
```

This test is mandatory because some implementation mistakes only appear in a specific region.

---

## 7. Pressure projection tests

`test_BE2_projection_second_order.m` must include at least two tests.

### 7.1 General velocity projection

Construct a periodic velocity field with nonzero divergence. After projection, check:

```text
norm(div(v_new)) << norm(div(v_tilde))
```

Also check:

```text
v3_new == v3_tilde
```

to near machine precision.

### 7.2 Already divergence-free velocity

Construct a divergence-free velocity field from a stream function:

```text
v1 =  d psi / dy
v2 = -d psi / dx
```

Then the pressure projection should make only a tiny change:

```text
norm(v_new - v_tilde) / norm(v_tilde) near roundoff
```

---

## 8. Report requirements

At the end of Round 01, create:

```text
be2_periodic/reports/codex_report_round_01.md
```

The report must include:

1. modified file list;
2. new file list;
3. implementation summary for every core function;
4. exact test commands;
5. full test results;
6. Radau polynomial accuracy table;
7. Fourier derivative errors;
8. Poisson solver error and sign-check result;
9. pressure projection divergence before/after;
10. Q_epsilon projection seven-region coverage result;
11. confirmation that `../matlab/` was not modified;
12. unresolved questions and Round 02 recommendations.

---

## 9. Round 01 acceptance criteria

Round 01 is accepted only if:

1. `startup_be2; run_all_tests_be2` passes;
2. Q mapping roundtrip passes to near machine precision;
3. Radau rules include `s=1` and pass polynomial exactness tests;
4. Fourier derivative tests pass for smooth sin/cos fields;
5. Poisson sign test passes;
6. pressure projection reduces divergence to near roundoff;
7. `v3` is unchanged by pressure projection;
8. Q projection tests cover all seven regions;
9. no old MATLAB files are modified;
10. no second-order residual/JVP/Newton/GMRES code is introduced prematurely.
