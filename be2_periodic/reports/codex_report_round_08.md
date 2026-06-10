# Codex Report Round 08

## 1. Modified Files

- `be2_periodic/src/config/BE2_default_options.m`

The only modified existing file adds conservative default options for the
experimental Picard smoke solver and q-field admissibility checks.

## 2. Added Files

- `be2_periodic/docs/PICARD_SMOKE_SOLVER_SPEC.md`
- `be2_periodic/src/admissibility/BE2_is_qfield_admissible.m`
- `be2_periodic/src/admissibility/BE2_qfield_admissibility_diagnostics.m`
- `be2_periodic/src/admissibility/BE2_line_search_admissible_qfield.m`
- `be2_periodic/src/solver/BE2_initial_guess_second_order.m`
- `be2_periodic/src/solver/BE2_picard_smoke_solve.m`
- `be2_periodic/src/solver/BE2_step2_picard_smoke.m`
- `be2_periodic/examples/demo_BE2_picard_smoke_step.m`
- `be2_periodic/tests/test_BE2_qfield_admissibility.m`
- `be2_periodic/tests/test_BE2_line_search_admissible_qfield.m`
- `be2_periodic/tests/test_BE2_initial_guess_second_order.m`
- `be2_periodic/tests/test_BE2_picard_smoke_residual_decrease.m`
- `be2_periodic/tests/test_BE2_step2_picard_smoke.m`
- `be2_periodic/tests/test_BE2_short_run_picard_smoke.m`
- `be2_periodic/tests/test_BE2_residual_fixtures_unchanged_after_solver.m`
- `be2_periodic/reports/codex_report_round_08.md`

## 3. Picard Smoke Solver Update Formula

For current unknown `U_k = [q_k, v_k]`, the experimental solver computes the
Round 06 coupled residual `R_k = [RQ_k, Rv_k]` and proposes

```text
q_proposed = q_k - omega_q * RQ_k
v_proposed = v_k - omega_v * Rv_k / max(rho_s, eps)
```

Defaults are conservative:

- `picard_max_iter = 30`
- `picard_res_tol = 1e-8`
- `picard_omega_q = 0.2`
- `picard_omega_v = 0.2`
- `picard_min_alpha = 1e-12`
- `picard_max_line_search = 50`
- `picard_require_residual_decrease = true`
- `initial_guess_theta = 0`
- `admissibility_margin = 1e-10`

The solver uses q-field admissibility backtracking and optional residual
decrease backtracking.  It never projects `q_new`.  It is explicitly marked
experimental/smoke and is not a Newton-GMRES or production nonlinear solver.

## 4. q Admissibility Test Results

`test_BE2_qfield_admissibility` passed:

- near-isotropic q violation count: `0`
- out-of-range q violation count: `16`
- bad min eigenvalue: `-0.4`
- bad max eigenvalue: `0.7999999999999999`
- min eigenvalue error: `5.551115123125783e-17`
- max eigenvalue error: `1.110223024625157e-16`

## 5. Line Search Test Results

`test_BE2_line_search_admissible_qfield` passed:

- admissible proposal alpha: `1`
- backtracked alpha: `0.5`
- backtrack iterations: `2`
- impossible segment success flag: `0`
- failed alpha: `9.094947017729282e-13`
- line-segment error: `0`

The line search returns points on the line segment and does not project q.

## 6. Initial Guess Test Results

`test_BE2_initial_guess_second_order` passed:

- packed vector length: `128`
- q guess norm: `2.15`
- v guess norm: `0.1545758166438877`
- q admissible: `1`
- input mutation infinity norm: `0`

The test uses `initial_guess_theta=0.5` and verifies q backtracking can keep
the extrapolated guess admissible.

## 7. Residual Decrease Test Results

`test_BE2_picard_smoke_residual_decrease` passed on a `4 x 4` grid with
`dt=1e-5`:

- converged flag: `0`
- iterations: `8`
- initial residual norm: `1.356384725191307e-05`
- final residual norm: `8.998388855352588e-06`
- residual reduction ratio: `0.6634097751346648`
- minimum accepted alpha: `1`
- q min eigenvalue: `-0.02295112503274673`
- q max eigenvalue: `0.01998079296178212`
- reason: `max_iter_reached`

The smoke solver is allowed not to converge in this test, but residual must
decrease and q must remain physically admissible.

## 8. Stepper Projection Diagnostics

`test_BE2_step2_picard_smoke` passed:

- initial residual norm: `1.356384725191307e-05`
- final residual norm: `1.67864263986191e-08`
- residual reduction ratio: `0.001237585921372825`
- divergence before projection: `0.2341288958056732`
- divergence after projection: `7.900894546526767e-09`
- divergence reduction ratio: `3.374591811633752e-08`
- pressure mean: `5.115907697472721e-13`
- q state shift error: `0`
- v state shift error: `0`

The pressure projection is only applied after the residual solve, through the
existing `BE2_project_velocity_second_order` helper.

## 9. Short-Run Smoke Diagnostics

`test_BE2_short_run_picard_smoke` passed for `3` tiny steps with `dt=5e-6`:

- all q fields admissible: `1`
- max divergence after projection: `3.407699962063974e-09`
- max divergence reduction ratio: `1.43395894551143e-08`
- max residual reduction ratio: `0.001237875762667637`
- residual reduction ratios:
  `[0.0012377642 0.0012378758 0.0012378757]`

No long-time stability claim is made.

## 10. Residual Fixture Unchanged Test

`test_BE2_residual_fixtures_unchanged_after_solver` passed:

- fixture expected residual mutation error: `0`
- post-solver regression absolute error: `0`
- post-solver regression relative error: `0`

Round 07 fixture hashes remained unchanged:

- `BE2_residual_projection_stress_case_v1.mat`:
  `76f416e2b720c9ef1c518a6abb2b06823ec35c1411245c4d8e268a30d26ac8ad`
- `BE2_residual_regression_case_v1.mat`:
  `ced39508124b5528a059ec7e68fbe41a2c8191cb079ecc51e292b738a6a5e2ca`

## 11. Full Test Result

Executed:

```matlab
startup_be2
run_all_tests_be2
```

Result: all `47` BE2 tests passed.

## 12. Forbidden Audit

- No files under `matlab/` were modified.
- No Newton or GMRES files were added.
- No coupled analytic JVP or finite-difference JVP was added.
- No finite-difference matvec or finite-difference production path was added.
- No Dirichlet/LGL second-order version was added.
- No operator splitting routine was added.
- Round 04/05/06 residual formulas were not modified.
- Round 07 fixture files were not modified.
- q/v shape convention and coupled unknown packing order were not changed.

Search results:

- JVP production files remain only the pre-existing Round 02 analytic files:
  `BE2_Dmu_plus_jvp.m` and `BE2_Iplus_radau_periodic_jvp.m`.
- Finite-difference hits are only comments saying no finite-difference path is
  used.
- No new Legendre/LGL derivative calls were introduced.

## 13. Uncertainties

The Picard routine is intentionally a smoke solver.  It is reliable only for
the small-grid, small-`dt`, conservative damping cases covered by tests.  It
should not be treated as a production nonlinear method or as evidence that
larger time steps are stable.

## 14. Next Round Suggestions

- Add a solver-independent residual monitor that can be reused by Picard and
  future Newton-GMRES code.
- Before implementing Newton-GMRES, add fixed small-step solver fixtures that
  record only diagnostics, not full trajectories.
- Keep this Picard smoke solver separate from any future production stepper,
  so smoke tests remain a low-cost residual integration check.
