# Codex Report Round 05

## 1. Modified Files

No pre-existing source, test, documentation, or legacy MATLAB files were
modified.  Round 05 was implemented by adding new files under
`be2_periodic/`.

## 2. Added Files

- `be2_periodic/docs/MOMENTUM_RESIDUAL_SPEC.md`
- `be2_periodic/src/residual/BE2_advect_vfield_periodic.m`
- `be2_periodic/src/residual/BE2_pressure_gradient_periodic.m`
- `be2_periodic/src/residual/BE2_div_sym_kappa_periodic.m`
- `be2_periodic/src/residual/BE2_div_N_mu_periodic.m`
- `be2_periodic/src/residual/BE2_div_kappaM4_periodic.m`
- `be2_periodic/src/residual/BE2_gradQ_dot_mu_periodic.m`
- `be2_periodic/src/residual/BE2_residual_momentum_second_order_periodic.m`
- `be2_periodic/tests/test_BE2_advect_vfield_periodic.m`
- `be2_periodic/tests/test_BE2_pressure_gradient_periodic.m`
- `be2_periodic/tests/test_BE2_div_sym_kappa_periodic.m`
- `be2_periodic/tests/test_BE2_div_N_mu_periodic.m`
- `be2_periodic/tests/test_BE2_div_kappaM4_periodic.m`
- `be2_periodic/tests/test_BE2_gradQ_dot_mu_periodic.m`
- `be2_periodic/tests/test_BE2_residual_momentum_second_order_smoke.m`
- `be2_periodic/tests/test_BE2_residual_momentum_zero_terms.m`
- `be2_periodic/reports/codex_report_round_05.md`

## 3. Momentum Residual Formula

Implemented

```text
R_v =
rho_s * v_tilde_new
+ rho_s*dt/2 * [bar_v · grad(v_tilde_new)]
- c*dt * div(Nbar · Iplus(q_new,q_cur))
- eta*dt * div(kappa(v_tilde_new)+kappa(v_tilde_new)^T)
- c*zeta*I22*dt/(2*m0) * div(kappa(v_tilde_new)^T · M4bar)
- dt * [grad(qbar_raw) · Iplus(q_new,q_cur)]
-
{
rho_s * v_cur
- rho_s*dt/2 * [bar_v · grad(v_cur)]
- dt * grad(p_cur)
- c*dt * div(Nbar · mu_minus(qbar_raw))
+ eta*dt * div(kappa(v_cur)+kappa(v_cur)^T)
+ c*zeta*I22*dt/(2*m0) * div(kappa(v_cur)^T · M4bar)
- dt * [grad(qbar_raw) · mu_minus(qbar_raw)]
}.
```

`bar_v`, `qbar_raw`, `closure`, and `mu_minus_bar` are taken from
`BE2_make_Q_residual_context_periodic`.  `Iplus` is computed with
`BE2_Iplus_radau_periodic`.  No pressure projection or incompressibility
projection is performed inside the momentum residual.

## 4. Local Formula Sources

- `BE2_advect_vfield_periodic`: periodic Fourier form of
  `v_adv1*dx(v_i) + v_adv2*dy(v_i)`, with `v3` transported but not used as an
  advecting spatial velocity.
- `BE2_pressure_gradient_periodic`: Fourier `grad(p)` with third component
  fixed to zero.
- `BE2_div_sym_kappa_periodic`: Round 04 kappa convention
  `kappa_{i1}=dx(v_i)`, `kappa_{i2}=dy(v_i)`, `kappa_{i3}=0`.
- `BE2_div_N_mu_periodic`: coefficient expansion migrated from
  `matlab/computeDivNMuS_legendre.m`, replacing Legendre derivatives with
  `BE2_periodic_derivatives`.
- `BE2_div_kappaM4_periodic`: coefficient expansion migrated from
  `matlab/computeDivKappaM4_legendre.m`, replacing Legendre first/second
  derivatives with Fourier derivatives.
- `BE2_gradQ_dot_mu_periodic`: `main_second_order.tex` weighted contraction
  with `Lambda = [2/3, 2, 1/2, 1/2, 1/2]`.

## 5. Velocity Advection Test Results

`test_BE2_advect_vfield_periodic` passed:

- constant target infinity norm: `0`
- x-advection relative error: `1.301649665449772e-15`
- y-advection relative error: `1.347115128948347e-15`
- trigonometric relative error: `1.363421209731415e-15`

## 6. Pressure Gradient Test Results

`test_BE2_pressure_gradient_periodic` passed:

- constant gradient infinity norm: `0`
- analytic relative error: `1.161665635341515e-15`
- third component infinity norm: `0`

## 7. Viscous Term Test Results

`test_BE2_div_sym_kappa_periodic` passed:

- constant velocity infinity norm: `0`
- analytic relative error: `3.483637408068839e-15`
- third-component Laplacian relative error: `4.972074088381644e-15`

## 8. div(N * mu) Test Results

`test_BE2_div_N_mu_periodic` passed:

- zero-mu infinity norm: `0`
- constant `N` and `mu` infinity norm: `0`
- simple-block relative error: `1.034673401372782e-15`
- real-closure output norm: `0.1896476848503605`

## 9. div(kappa^T * M4) Test Results

`test_BE2_div_kappaM4_periodic` passed:

- constant velocity infinity norm: `0`
- simple-block relative error: `4.628118258195614e-15`
- `v3` contribution norm: `0.7542472332656508`
- real-closure output norm: `0.05691129651028813`

## 10. grad(Q) * mu Test Results

`test_BE2_gradQ_dot_mu_periodic` passed:

- constant `q` infinity norm: `0`
- zero-`mu` infinity norm: `0`
- simple weighted relative error: `9.375577926113485e-16`
- third component infinity norm: `0`
- smooth field output norm: `0.004772253136622154`

## 11. Momentum Residual Tests

`test_BE2_residual_momentum_second_order_smoke` passed:

- residual norm: `0.217223975873646`
- `ctx.qbar_raw` mutation error: `0`
- projection count from context: `0`
- left norm: `0.7290086588081131`
- right norm: `0.7269853299422043`
- `divN_Iplus` norm: `0.2129757922435586`
- `divKM4_new` norm: `0.1158773861395446`

`test_BE2_residual_momentum_zero_terms` passed:

- zero velocity local-term infinity norm: `0`
- constant-q gradQ term infinity norm: `0`
- constant-q divN term infinity norm: `0`
- constant-q residual infinity norm: `0`
- terms algebra relative error: `0`

## 12. Forbidden File Audit

No forbidden legacy files were modified.  In particular, no files under
`matlab/` were changed.

## 13. Forbidden Feature Audit

No coupled residual, second-order stepper, Newton-GMRES, JVP solver, operator
splitting, or Dirichlet/LGL second-order implementation was added.  The audit
for filenames containing coupled/stepper/newton/gmres/jvp found only the
pre-existing Round 02 chemistry/quadrature JVP files:

- `be2_periodic/src/chemistry/BE2_Dmu_plus_jvp.m`
- `be2_periodic/src/quadrature/BE2_Iplus_radau_periodic_jvp.m`
- `be2_periodic/tests/test_BE2_Dmu_plus_jvp_direct.m`
- `be2_periodic/tests/test_BE2_Iplus_radau_jvp.m`

No production finite-difference path was introduced.  New residual source
files use `BE2_periodic_derivatives` and do not call
`BE_legendre_derivatives` or `BE_legendre_operators`.

## 14. Uncertainties

The implementation treats `closure.N` as the legacy `m4P` block used by
`computeDivNMuS_legendre.m`, and `closure.M4` as the legacy fourth-order
closure block used by `computeDivKappaM4_legendre.m`.  This matches the
Round 03 closure wrapper and is covered by simple-block tests, but future
coupled validation should compare against a full legacy reference case when
one is available.

## 15. Next Round Suggestions

- Add an analytic or legacy-reference benchmark for the combined Q and
  momentum residuals before introducing a coupled residual.
- Implement a formal residual context for momentum if more frozen quantities
  are needed by the future coupled solve.
- Add JVPs only after the residual formulas are locked and independently
  regression-tested.

## Test Command

Executed:

```matlab
startup_be2
run_all_tests_be2
```

Result: all `31` BE2 tests passed.
