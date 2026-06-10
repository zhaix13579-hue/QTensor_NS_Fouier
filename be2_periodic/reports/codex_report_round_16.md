# Codex Report Round 16

## 1. Modified Files

- `be2_periodic/tests/test_BE2_jvp_operator_no_fd_matvec.m`
  - Updated the audit to allow the explicitly permitted smoke stepper name
    while still forbidding production Newton/GMRES driver names.
- `be2_periodic/tests/test_BE2_newton_proposal_no_fd_matvec.m`
  - Same audit update for the new smoke stepper.

## 2. Added Files

- `be2_periodic/docs/NEWTON_SMOKE_STEPPER_SPEC.md`
- `be2_periodic/src/solver/BE2_step2_newton_smoke.m`
- `be2_periodic/src/diagnostics/BE2_step_diagnostics_summary.m`
- `be2_periodic/examples/demo_BE2_newton_smoke_step.m`
- `be2_periodic/tests/test_BE2_step2_newton_smoke.m`
- `be2_periodic/tests/test_BE2_short_run_newton_smoke.m`
- `be2_periodic/tests/test_BE2_newton_smoke_step_projection.m`
- `be2_periodic/tests/test_BE2_newton_smoke_step_state_shift.m`
- `be2_periodic/tests/test_BE2_newton_smoke_step_no_fd_no_production.m`
- `be2_periodic/tests/test_BE2_newton_smoke_step_fixtures_unchanged.m`
- `be2_periodic/reports/codex_report_round_16.md`

## 3. Newton Smoke Stepper Algorithm

`BE2_step2_newton_smoke` performs one small diagnostic step:

1. Build `U0 = [q_guess, v_tilde_guess]` using
   `BE2_initial_guess_second_order`.
2. Run `BE2_newton_smoke_solve`.
3. Unpack `q_new, v_tilde_new`.
4. Apply `BE2_project_velocity_second_order(v_tilde_new, p_cur, ops, params)`.
5. Return:

```matlab
state_new.q_prev = q_cur;
state_new.q_cur  = q_new;
state_new.v_prev = v_cur;
state_new.v_cur  = v_new;
state_new.p_cur  = p_new;
state_new.v_tilde_new = v_tilde_new;
```

Pressure projection is only applied after the nonlinear smoke solve.  The
residual assembly and Newton smoke solve remain projection-free.

## 4. Single-Step Residual Result

`test_BE2_step2_newton_smoke` passed on a `4 x 4`, `dt=1e-5` smooth case:

- initial residual norm: `1.240443922852574e-05`
- final residual norm: `3.511946059349733e-14`
- residual reduction ratio: `2.831200987525114e-09`
- q admissible: `true`
- used analytic JVP: `true`
- step accepted: `true`
- reason: `residual_tolerance`

## 5. Projection Diagnostics

`test_BE2_newton_smoke_step_projection` passed:

- divergence before projection: `0.2341300411595576`
- divergence after projection: `7.880413756961026e-09`
- divergence reduction ratio: `7.880413756961026e-09`
- `v3` projection change norm: `0`
- pressure mean: `4.263256414560601e-13`
- `proj_info.v3_change_norm`: `0`

## 6. q Admissibility And Margin

Single-step q diagnostics:

- min lambda: `-0.02294973041960676`
- max lambda: `0.01997956062450655`
- distance to lower bound: `0.3103836029137266`
- distance to upper bound: `0.6466871060421601`
- close-to-boundary flag: `false`
- q admissible: `true`

q is preserved by line search only; no direct q projection is used.

## 7. State Shift Diagnostics

`test_BE2_newton_smoke_step_state_shift` passed:

- `state_new.q_prev == q_cur`: error `0`
- `state_new.v_prev == v_cur`: error `0`
- `state_new.v_cur` equals independently projected velocity: error `0`
- `state_new.p_cur` equals independently projected pressure: error `0`
- input mutation error: `0`
- `state_new.q_cur` norm: `0.1144009792705384`
- `state_new.v_cur` norm: `0.09267156049593814`

## 8. Short-Run Diagnostics

`test_BE2_short_run_newton_smoke` ran 3 very small steps and passed:

- steps: `3`
- max residual reduction ratio: `2.831200987525114e-09`
- max divergence reduction ratio: `7.880413756961026e-09`
- max absolute pressure mean: `4.263256414560601e-13`
- minimum q distance to lower bound: `0.3103836029137266`
- any q boundary warning: `false`
- residual reduction ratios:
  `[2.831201e-09, 8.3796469e-15, 8.0770297e-15]`
- divergence reduction ratios:
  `[7.8804138e-09, 3.1711867e-09, 2.1819612e-09]`

This is still a short smoke run, not a long simulation.

## 9. Fixture Unchanged Check

`test_BE2_newton_smoke_step_fixtures_unchanged` passed:

- fixture count checked: `6`
- coupled residual regression relative error: `0`
- operator/direct JVP error: `0`

Fixture hashes after Round 16:

- `BE2_coupled_directional_audit_case_v1.mat`:
  `80bb3e6973f7d11d833592a7049abcaa0d72145db6e3c0f3174eeff61a0055a7`
- `BE2_picard_smoke_diagnostics_case_v1.mat`:
  `a305d560778ffb0a7ea2e81abec6491e212c601b88e60c52dbfaa84058b0e3df`
- `BE2_residual_projection_stress_case_v1.mat`:
  `76f416e2b720c9ef1c518a6abb2b06823ec35c1411245c4d8e268a30d26ac8ad`
- `BE2_residual_regression_case_v1.mat`:
  `ced39508124b5528a059ec7e68fbe41a2c8191cb079ecc51e292b738a6a5e2ca`
- `BE2_newton_smoke_diagnostics_case_v1.mat`:
  `de422ab9e40896ff91b0d568c8faf1beafa26567a3de9bbd3ecc2ee47f7cf451`
- `BE2_newton_projection_stress_diagnostics_case_v1.mat`:
  `320ef92c04d982360af68d376b740d413a0e572ce0afe594b46a539b9564b457`

## 10. No-FD / No-Production Audit

`test_BE2_newton_smoke_step_no_fd_no_production` passed:

- forbidden numerical matvec pattern hit count: `0`
- forbidden production file count: `0`
- Legendre/LGL derivative hit count: `0`
- smoke stepper marked smoke: `true`
- GMRES uses analytic `op.apply`: `true`

Additional shell audit found:

- no forbidden numerical matvec patterns in `src/diagnostics`, `src/jvp`,
  `src/residual`, or `src/solver`;
- no `BE2_step2_newton.m`, `BE2_run_newton_trajectory.m`,
  `BE2_time_integrator.m`, or `BE2_newton_gmres_solve.m`;
- no `BE_legendre_derivatives` or `BE_legendre_operators` calls under
  `be2_periodic/src`.

## 11. Forbidden File Audit

- No production stepper was added.
- No trajectory runner or long simulation was added.
- Scaling diagnostics were not connected to solver defaults.
- Round 04/05/06 residual formulas were not modified.
- Round 10/11 analytic JVP formulas were not modified.
- Round 07/09/14 fixtures were not modified.
- No files under `matlab/` were modified.
- No Dirichlet/LGL second-order path was added.
- q/v shape convention and coupled unknown packing order were not changed.

## 12. Full Test Result

Executed:

```matlab
startup_be2
run_all_tests_be2
```

Result: all `87` BE2 tests passed.

## 13. Uncertainties

The Newton smoke stepper is validated only on very small grids and very small
time steps.  It demonstrates the solve-then-project interface and diagnostics,
but it is not a robustness claim for larger time steps or long simulations.

The pressure projection is still a post-solve incompressibility correction and
is not part of the coupled residual or Newton smoke solve.

## 14. Next Round Suggestions

- Add a small regression fixture for one Newton smoke step summary if future
  changes need a stable guard.
- Add optional step-level comparison between Picard smoke and Newton smoke
  diagnostics on identical input.
- Keep this smoke stepper separate from any future production stepper until
  production solver policy is explicitly requested.
