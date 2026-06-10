# Codex Report Round 10

## 1. Modified Files

No existing source, test, fixture, or legacy MATLAB files were modified.
Round 10 added the first frozen-context analytic coupled JVP implementation
and tests.

## 2. Added Files

- `be2_periodic/docs/COUPLED_JVP_SPEC.md`
- `be2_periodic/src/jvp/BE2_jvp_Iplus_periodic.m`
- `be2_periodic/src/jvp/BE2_jvp_advect_q_unknown_v_periodic.m`
- `be2_periodic/src/jvp/BE2_jvp_kappaTN_unknown_v_periodic.m`
- `be2_periodic/src/jvp/BE2_jvp_residual_Q_second_order_periodic.m`
- `be2_periodic/src/jvp/BE2_jvp_residual_momentum_second_order_periodic.m`
- `be2_periodic/src/jvp/BE2_jvp_residual_coupled_second_order_periodic.m`
- `be2_periodic/tests/test_BE2_jvp_Iplus_periodic.m`
- `be2_periodic/tests/test_BE2_jvp_Q_residual_frozen_context.m`
- `be2_periodic/tests/test_BE2_jvp_momentum_residual_frozen_context.m`
- `be2_periodic/tests/test_BE2_jvp_coupled_frozen_context.m`
- `be2_periodic/tests/test_BE2_jvp_no_production_fd.m`
- `be2_periodic/reports/codex_report_round_10.md`

## 3. Frozen-Context JVP Assumption

The JVP computes

```text
J(U_base)[dU],  U = [q_new, v_tilde_new].
```

Frozen data:

- `q_cur`, `q_prev`
- `v_cur`, `v_prev`
- `p_cur`
- `ctx = BE2_make_Q_residual_context_periodic(...)`
- closure, `qbar_raw`, `vbar`, `mu_minus_bar`

Only `q_new` and `v_tilde_new` are differentiated.  This matches the current
time-step unknown for a future nonlinear solve.

## 4. Iplus JVP Test Results

`test_BE2_jvp_Iplus_periodic` passed with `c24=0.05`:

- `nq`: `[2 3 5]`
- wrapper/direct Round 02 JVP relative errors: `[0 0 0]`
- center-difference audit relative errors:
  `[2.0624712e-10 2.0521196e-10 1.4191092e-10]`
- max wrapper relative error: `0`
- max center-difference audit relative error: `2.06247124824129e-10`
- audit epsilon: `1e-6`

## 5. Q Residual JVP Test Results

Frozen-context formula:

```text
D R_Q[dq,dv] =
dq
+ dt/2 * adv(dv, qbar_raw)
+ dt * Mbar * DIplus[dq]
- c*dt/2 * KN(dv).
```

`test_BE2_jvp_Q_residual_frozen_context` passed:

- only-dq relative error: `6.327467611278537e-12`
- only-dv relative error: `3.622588422250657e-12`
- mixed relative error: `7.066860736852935e-12`
- audit epsilon: `1e-6`

## 6. Momentum Residual JVP Test Results

Frozen-context formula:

```text
D R_v[dq,dv] =
rho_s * dv
+ rho_s*dt/2 * adv(vbar, dv)
- c*dt * div(Nbar * DIplus[dq])
- eta*dt * div_sym_kappa(dv)
- c*zeta*I22*dt/(2*m0) * div_kappaM4(dv)
- dt * gradQ_dot_mu(qbar_raw, DIplus[dq]).
```

`test_BE2_jvp_momentum_residual_frozen_context` passed:

- only-dq relative error: `1.301339581764348e-11`
- only-dv relative error: `1.998345993584646e-11`
- mixed relative error: `2.130312890538999e-11`
- audit epsilon: `1e-6`

## 7. Coupled JVP Directional Audit

`test_BE2_jvp_coupled_frozen_context` used the Round 09 fixture
`BE2_coupled_directional_audit_case_v1.mat`.

Results:

- selected epsilon: `1e-5`
- selected epsilon index: `3`
- fixture relative error: `2.290900198945583e-12`
- recomputed center-difference audit relative error:
  `2.290900198945583e-12`
- `JdU` norm: `1.107347496555859`
- `JRQ` norm: `0.5479693766921095`
- `JRv` norm: `0.9622619395654123`

## 8. No-Production-FD Audit

`test_BE2_jvp_no_production_fd` passed:

- production forbidden hit count: `0`
- utility contains audit differencing helper: `1`
- test contains audit differencing helper: `1`

The search over `src/jvp`, `src/residual`, and `src/solver` found no
center-difference or finite-difference production implementation patterns.
Center-difference checks remain only in tests and the Round 09 audit fixture
utility.

## 9. Forbidden File Audit

- No Newton-GMRES driver was added.
- No production numerical-difference JVP was added.
- Round 04/05/06 residual formulas were not modified.
- Round 07 and Round 09 fixtures were not modified.  Current fixture hashes:
  - `BE2_coupled_directional_audit_case_v1.mat`:
    `80bb3e6973f7d11d833592a7049abcaa0d72145db6e3c0f3174eeff61a0055a7`
  - `BE2_picard_smoke_diagnostics_case_v1.mat`:
    `a305d560778ffb0a7ea2e81abec6491e212c601b88e60c52dbfaa84058b0e3df`
  - `BE2_residual_projection_stress_case_v1.mat`:
    `76f416e2b720c9ef1c518a6abb2b06823ec35c1411245c4d8e268a30d26ac8ad`
  - `BE2_residual_regression_case_v1.mat`:
    `ced39508124b5528a059ec7e68fbe41a2c8191cb079ecc51e292b738a6a5e2ca`
- No files under `matlab/` were modified.
- No Dirichlet/LGL second-order implementation was added.
- q/v shape convention and coupled unknown packing order were not changed.
- No `BE_legendre_derivatives` or `BE_legendre_operators` calls exist under
  `be2_periodic/src`.

## 10. Full Test Result

Executed:

```matlab
startup_be2
run_all_tests_be2
```

Result: all `56` BE2 tests passed.

## 11. Uncertainties

This is the first frozen-context JVP.  It intentionally does not include
derivatives of history fields, qbar/vbar extrapolation, closure projection,
closure tensors, or `mu_minus_bar`.  That is appropriate for a current-step
unknown solve, but future solver designs should keep this assumption explicit.

The production JVP relies on already migrated local linear operators for
`div(N*mu)`, `div(kappa^T*M4)`, and `kappa^T*N`.  The Round 05 uncertainty
about legacy closure tensor conventions remains relevant for full
legacy-reference validation.

## 12. Next Round Suggestions

- Add a matrix-free JVP wrapper for solver use that calls this analytic JVP,
  still without introducing Newton-GMRES until convergence policy is defined.
- Add more directional audit fixtures, including zero-velocity and projection
  stress contexts, before broadening solver tests.
- If future work differentiates closure or qbar policies, keep it in a
  separate non-frozen-context JVP path so the current Newton-step JVP remains
  stable.
