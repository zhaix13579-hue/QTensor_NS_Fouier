# Codex Report Round 13

## 1. Modified Files

- `be2_periodic/src/config/BE2_default_options.m`
  - Added bounded Newton smoke loop defaults.

## 2. Added Files

- `be2_periodic/docs/NEWTON_SMOKE_SOLVER_SPEC.md`
- `be2_periodic/src/solver/BE2_newton_smoke_solve.m`
- `be2_periodic/tests/test_BE2_newton_smoke_solve_convergence.m`
- `be2_periodic/tests/test_BE2_newton_smoke_projection_stress.m`
- `be2_periodic/tests/test_BE2_newton_smoke_monitor.m`
- `be2_periodic/tests/test_BE2_newton_smoke_no_fd_matvec.m`
- `be2_periodic/reports/codex_report_round_13.md`

## 3. Newton Smoke Loop Algorithm

`BE2_newton_smoke_solve` is a bounded experimental nonlinear residual loop.
It starts from packed `U0=[q_guess,v_tilde_guess]`, evaluates the coupled
residual, initializes `BE2_residual_monitor`, then repeatedly calls the Round
12 one-shot proposal:

```matlab
[U_trial, proposal_info] = BE2_newton_proposal_once(...)
```

Only accepted, residual-decreasing, q-admissible proposals update
`U_current`.  Rejected proposals stop the smoke loop with a recorded reason.

The smoke loop does not perform pressure projection, does not advance stored
time levels, and does not implement a production Newton-GMRES solver.

New defaults:

```matlab
opts.newton_smoke_max_iter = 6;
opts.newton_smoke_res_tol = 1e-10;
opts.newton_smoke_require_monotone = true;
opts.newton_smoke_min_reduction = 0.0;
```

## 4. Smooth Convergence Test

`test_BE2_newton_smoke_solve_convergence` passed on a `4 x 4` smooth case with
`dt=1e-5`:

- converged: `true`
- iterations: `1`
- reason: `residual_tolerance`
- initial residual norm: `1.240443922852574e-05`
- final residual norm: `3.511946059349733e-14`
- residual reduction ratio: `2.831200987525114e-09`
- accepted alpha history: `[1]`
- GMRES relres: `2.857607603864209e-09`
- q eigenvalue range after solve:
  `[-0.02294973041960676, 0.01997956062450655]`

The residual was monotone nonincreasing and q remained admissible.

## 5. Projection-Stress Test

`test_BE2_newton_smoke_projection_stress` reused the Round 07
projection-stress fixture and passed:

- converged: `false`
- iterations: `3`
- reason: `max_iter_reached`
- residual norms:
  `[4.729539653669177, 2.767543007268283, 1.4177471, 1.311579526322736]`
- residual reduction ratio: `0.277316530226195`
- accepted alpha history: `[0.5, 0.5, 0.0625]`
- GMRES flags: `[0, 0, 0]`
- GMRES relres:
  `[2.8666466e-07, 1.6758631e-08, 9.2499736e-07]`
- projection count: `16`
- max projection correction: `0.18`
- `qbar_raw` mutation error: `0`
- `qbar_proj - qbar_raw` infinity norm: `0.27`
- q eigenvalue range after solve:
  `[-0.3327391817026057, 0.6039361770112153]`

This test intentionally accepts non-convergence at the max smoke iteration.
It verifies repeated residual decrease and preserves the raw/projected qbar
closure policy.

## 6. Monitor Test

`test_BE2_newton_smoke_monitor` passed:

- monitor records: `2`
- accepted iterations: `1`
- initial residual norm: `1.240443922852574e-05`
- final residual norm: `3.511946059349733e-14`
- residual reduction ratio: `2.831200987525114e-09`
- alpha history: `[1]`
- q min-lambda history:
  `[-0.022951833, -0.02294973041960676]`
- q max-lambda history:
  `[0.019981418, 0.01997956062450655]`
- input mutation error: `0`

The monitor summary matched `solve_info` initial/final residuals, reason, and
convergence status.

## 7. GMRES Per-Round Diagnostics

Smooth case:

- attempts: `1`
- flags: `[0]`
- relres: `[2.857607603864209e-09]`
- accepted alpha: `[1]`

Projection-stress case:

- attempts: `3`
- flags: `[0, 0, 0]`
- relres:
  `[2.8666466e-07, 1.6758631e-08, 9.2499736e-07]`
- accepted alpha:
  `[0.5, 0.5, 0.0625]`

All correction attempts reported `used_analytic_jvp = true`.

## 8. q Admissibility Diagnostics

Smooth final q:

- min eigenvalue: `-0.02294973041960676`
- max eigenvalue: `0.01997956062450655`

Projection-stress final q:

- min eigenvalue: `-0.3327391817026057`
- max eigenvalue: `0.6039361770112153`

Both satisfy the physical admissibility bounds used by the solver line
search.  No direct q projection is used by the smoke solver.

## 9. No-FD Matvec Audit

`test_BE2_newton_smoke_no_fd_matvec` passed:

- forbidden numerical matvec pattern hit count: `0`
- forbidden production driver file count: `0`
- `BE2_newton_smoke_solve` reuses `BE2_newton_proposal_once`
- GMRES correction wrapper uses `op.apply`

Additional shell audit found no forbidden numerical-differencing patterns in
`be2_periodic/src/jvp`, `be2_periodic/src/residual`, or
`be2_periodic/src/solver`.

## 10. Forbidden File Audit

- No production Newton-GMRES solver was added.
- No complete production time stepper was added.
- No trajectory runner was added.
- No pressure projection step was added inside the smoke loop.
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
- No Dirichlet/LGL second-order path was added.
- q/v shape convention and coupled unknown packing order were not changed.

## 11. Full Test Result

Executed:

```matlab
startup_be2
run_all_tests_be2
```

Result: all `70` BE2 tests passed.

## 12. Uncertainties

The smooth case reaches the residual tolerance after one accepted proposal,
so it verifies early convergence more than long repeated behavior.  The
projection-stress case exercises repeated accepted proposals and residual
decrease but does not converge within the intentionally small smoke limit.

The JVP remains frozen-context: qbar extrapolation and closure projection are
not differentiated.

## 13. Next Round Suggestions

- Add scaling/preconditioning diagnostics for the matrix-free operator before
  attempting larger smoke cases.
- Add a Newton smoke fixture that freezes only high-level diagnostics, similar
  to the Picard diagnostics fixture.
- Keep pressure projection and state shifting outside this smoke solver until
  a production stepper is explicitly requested.
