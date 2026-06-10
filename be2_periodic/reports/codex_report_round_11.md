# Codex Report Round 11

## 1. Modified Files

No existing source, test, fixture, or legacy MATLAB files were modified.
Round 11 added the matrix-free JVP operator wrapper, tests, and documentation.

## 2. Added Files

- `be2_periodic/docs/MATRIX_FREE_JVP_SPEC.md`
- `be2_periodic/src/jvp/BE2_make_jvp_operator_periodic.m`
- `be2_periodic/src/jvp/BE2_apply_jvp_operator_periodic.m`
- `be2_periodic/tests/test_BE2_jvp_operator_linearity.m`
- `be2_periodic/tests/test_BE2_jvp_operator_matches_direct.m`
- `be2_periodic/tests/test_BE2_gmres_jvp_operator_smoke.m`
- `be2_periodic/tests/test_BE2_jvp_zero_velocity_fixture.m`
- `be2_periodic/tests/test_BE2_jvp_projection_stress_fixture.m`
- `be2_periodic/tests/test_BE2_jvp_operator_no_fd_matvec.m`
- `be2_periodic/reports/codex_report_round_11.md`

## 3. Matrix-Free JVP Operator Interface

New constructor:

```matlab
op = BE2_make_jvp_operator_periodic( ...
    U_base_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts)
```

The returned operator contains:

- `op.apply`
- `op.size`
- `op.U_base_vec`
- `op.R_base`
- `op.R_base_norm`
- `op.ctx`
- `op.params_summary`
- `op.opts_summary`

`op.apply(dU)` calls the Round 10 analytic frozen-context coupled JVP:

```matlab
BE2_jvp_residual_coupled_second_order_periodic(...)
```

It does not use residual differencing.  `BE2_apply_jvp_operator_periodic(op,
dU)` is a named wrapper around `op.apply`.

## 4. JVP Operator Linearity

`test_BE2_jvp_operator_linearity` passed:

- coefficients: `a = 0.37`, `b = -1.21`
- relative linearity error: `1.957625255111991e-16`
- `J(a*dU1+b*dU2)` norm: `1.492949597158527`
- `a*J(dU1)+b*J(dU2)` norm: `1.492949597158527`

## 5. Operator/Direct JVP Consistency

`test_BE2_jvp_operator_matches_direct` passed:

- operator/direct JVP relative error: `0`
- operator/direct `R_base` relative error: `0`
- `R_base_norm`: `0.05196063015114649`
- operator size: `[128 128]`

## 6. GMRES Smoke Test

`test_BE2_gmres_jvp_operator_smoke` passed using MATLAB `gmres` on

```text
J dU = -R_base.
```

Results:

- `flag`: `0`
- `relres`: `1.649873819967038e-06`
- `iter`: `[1 2]`
- initial GMRES residual: `0.05196063015114649`
- final GMRES residual: `8.572848335225832e-08`
- residual reduction ratio: `1.64987381990722e-06`
- explicit linear residual ratio: `1.649873819967038e-06`
- correction norm: `0.04521131516693585`

This only verifies matrix-free analytic JVP compatibility with GMRES.  No
Newton nonlinear driver was added.

## 7. Zero-Velocity JVP Audit

`test_BE2_jvp_zero_velocity_fixture` passed:

- Q only-dq velocity-driven terms infinity norm: `0`
- momentum only-dq velocity-driven terms infinity norm: `0`
- momentum only-dq `div(N*DIplus)` norm: `1.417826657334`
- momentum only-dq `gradQ*DIplus` norm: `0.01681765663011`
- mixed direction center-difference audit relative error:
  `7.2101361203865e-12`
- mixed velocity advection norm: `0`

Center-difference appears only inside the test audit, not in production.

## 8. Projection-Stress JVP Audit

`test_BE2_jvp_projection_stress_fixture` used the Round 07
projection-stress fixture and passed:

- projection count: `16`
- max projection correction: `0.18`
- `qbar_raw` mutation error: `0`
- `qbar_proj - qbar_raw` infinity norm: `0.27`
- center-difference audit relative error: `1.168147511396637e-09`
- `JdU` norm: `1.312646847381744`
- q base norm: `0.1146883385694137`
- v base norm: `0.2756095003398217`

Because context is frozen, closure projection is not differentiated.

## 9. No-FD Matvec Audit

`test_BE2_jvp_operator_no_fd_matvec` passed:

- JVP forbidden pattern hit count: `0`
- forbidden Newton/GMRES solver file count: `0`

Additional audit searches found:

- no center-difference or finite-difference production patterns in
  `src/jvp`, `src/residual`, or `src/solver`;
- no Newton/GMRES production files under `be2_periodic/src`;
- no `BE_legendre_derivatives` or `BE_legendre_operators` calls under
  `be2_periodic/src`.

## 10. Forbidden File Audit

- No Newton nonlinear driver was added.
- No complete production time stepper was added.
- Round 04/05/06 residual formulas were not modified.
- Round 07/09 fixtures were not modified.  Current hashes:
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

## 11. Full Test Result

Executed:

```matlab
startup_be2
run_all_tests_be2
```

Result: all `62` BE2 tests passed.

## 12. Uncertainties

The GMRES smoke case is small and well behaved.  It demonstrates that the
analytic matrix-free JVP can be called by GMRES and reduce the linearized
residual, but it does not establish nonlinear convergence or robustness for
larger time steps.

The projection-stress JVP intentionally freezes the projected closure context.
If a future method differentiates closure projection or qbar extrapolation,
that should be implemented as a separate non-frozen-context JVP path.

## 13. Next Round Suggestions

- Add an explicit Newton step proposal object that uses this operator but
  still stops short of a full nonlinear driver.
- Add optional left/right scaling diagnostics before attempting larger GMRES
  systems.
- Keep the existing GMRES smoke test as the guardrail that future solver code
  uses analytic matvecs, not residual differencing.
