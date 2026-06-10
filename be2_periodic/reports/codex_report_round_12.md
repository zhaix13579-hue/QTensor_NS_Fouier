# Codex Report Round 12

## 1. Modified Files

- `be2_periodic/src/config/BE2_default_options.m`
  - Added conservative GMRES and Newton proposal line-search defaults.
- `be2_periodic/tests/test_BE2_jvp_operator_no_fd_matvec.m`
  - Updated the Round 11 audit to allow the explicitly permitted Round 12
    one-shot proposal/correction files while still forbidding full
    Newton/GMRES drivers.

## 2. Added Files

- `be2_periodic/docs/NEWTON_PROPOSAL_SPEC.md`
- `be2_periodic/src/solver/BE2_gmres_solve_jvp_correction.m`
- `be2_periodic/src/solver/BE2_line_search_newton_proposal.m`
- `be2_periodic/src/solver/BE2_newton_proposal_once.m`
- `be2_periodic/tests/test_BE2_gmres_solve_jvp_correction.m`
- `be2_periodic/tests/test_BE2_newton_proposal_once_smoke.m`
- `be2_periodic/tests/test_BE2_newton_proposal_projection_stress.m`
- `be2_periodic/tests/test_BE2_newton_proposal_no_fd_matvec.m`
- `be2_periodic/reports/codex_report_round_12.md`

## 3. GMRES Correction Wrapper

`BE2_gmres_solve_jvp_correction(op, R_base, opts)` solves

```text
J(U_base) * deltaU = -R_base
```

with MATLAB `gmres`, using only `op.apply` from the Round 11 matrix-free
analytic frozen-context JVP operator.  It returns `deltaU` plus diagnostics:

- `flag`
- `relres`
- `iter`
- `resvec`
- initial/final linear residual norms
- linear residual reduction ratio
- `deltaU_norm`
- `used_analytic_jvp = true`

New defaults:

```matlab
opts.gmres_restart = [];
opts.gmres_tol = 1e-6;
opts.gmres_maxit = 30;
```

## 4. GMRES Linear Residual Test

`test_BE2_gmres_solve_jvp_correction` passed:

- `flag`: `0`
- `relres`: `6.246410051347085e-09`
- `iter`: `[1 3]`
- linear residual ratio:
  `6.246410051347085e-09`
- `deltaU_norm`: `0.04521131516774356`
- `used_analytic_jvp`: `true`

## 5. Newton Proposal Line Search

`BE2_line_search_newton_proposal` uses

```text
U_trial = U_base + alpha * deltaU
```

because GMRES solves `J*deltaU = -R`.  It starts from `alpha=1`, unpacks the
q component, checks physical admissibility, and then evaluates the coupled
residual norm.  It never projects `q_trial`.

Default acceptance uses Armijo decrease:

```text
norm(R_trial) <= (1 - opts.newton_armijo_c * alpha) * norm(R_base)
```

with defaults:

```matlab
opts.newton_min_alpha = 1e-12;
opts.newton_max_line_search = 50;
opts.newton_armijo_c = 1e-4;
opts.newton_require_residual_decrease = true;
```

If `opts.newton_armijo_c <= 0`, the implementation falls back to strict
monotone residual decrease.

## 6. Smoke Proposal Result

`test_BE2_newton_proposal_once_smoke` passed on a `4 x 4` smooth admissible
case with `dt=1e-5`:

- accepted: `true`
- base residual norm: `1.240443922852574e-05`
- trial residual norm: `3.511946059349733e-14`
- residual reduction ratio: `2.831200987525114e-09`
- accepted alpha: `1`
- backtracks: `0`
- linear residual reduction ratio: `2.857607603864209e-09`
- q eigenvalue range after proposal:
  `[-0.02294973041960676, 0.01997956062450655]`

## 7. Projection-Stress Proposal Result

`test_BE2_newton_proposal_projection_stress` reused the Round 07
projection-stress fixture and passed:

- accepted: `true`
- reason: `accepted`
- accepted alpha: `0.5`
- backtracks: `1`
- base residual norm: `4.729539653669177`
- trial residual norm: `2.767543007268283`
- residual reduction ratio: `0.5851611805646292`
- projection count: `16`
- max projection correction: `0.18`
- `qbar_raw` mutation error: `0`
- `qbar_proj - qbar_raw` infinity norm: `0.27`
- q eigenvalue range after proposal:
  `[-0.2427837692671401, 0.3955488909683196]`

The proposal preserved the Round 04 closure policy: closure uses projected
`qbar`, but `qbar_raw` is not permanently replaced.

## 8. No-FD Matvec Audit

`test_BE2_newton_proposal_no_fd_matvec` passed:

- forbidden numerical matvec pattern hit count: `0`
- forbidden Newton/GMRES driver file count: `0`
- GMRES correction wrapper calls `gmres` with `op.apply`
- one-shot proposal uses `BE2_make_jvp_operator_periodic`

Additional shell audit found no forbidden numerical-differencing patterns in
`be2_periodic/src/jvp`, `be2_periodic/src/residual`, or
`be2_periodic/src/solver`.

## 9. Forbidden File Audit

- No complete Newton nonlinear driver was added.
- No complete production time stepper was added.
- No Round 04/05/06 residual formula was modified.
- No Round 07/09 fixture was modified.  Current fixture hashes:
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

## 10. Full Test Result

Executed:

```matlab
startup_be2
run_all_tests_be2
```

Result: all `66` BE2 tests passed.

## 11. Uncertainties

The proposal is only a single damped correction.  It demonstrates that the
analytic matrix-free JVP can produce an admissible residual-decreasing trial
on small cases, including a projection-stress case, but it does not establish
nonlinear convergence for repeated Newton iterations.

The projection-stress case still uses frozen-context JVP semantics.  Closure
projection and qbar extrapolation are not differentiated.

## 12. Next Round Suggestions

- Add a bounded Newton smoke loop only if explicitly allowed, reusing this
  one-shot proposal and stopping before production stepper semantics.
- Add scaling/preconditioning diagnostics for the matrix-free operator before
  trying larger grids.
- Keep the no-FD matvec audit as a hard guardrail for future GMRES code.
