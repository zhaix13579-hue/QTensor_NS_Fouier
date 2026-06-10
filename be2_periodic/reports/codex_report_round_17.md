# Round 17 Codex Report

## 1. Modified Files

No existing production residual, JVP, solver, or legacy `../matlab/` files were modified in this round.

## 2. New Files

- `be2_periodic/docs/SMOKE_STEPPER_COMPARISON_SPEC.md`
- `be2_periodic/src/diagnostics/BE2_step_summary_fixture.m`
- `be2_periodic/src/diagnostics/BE2_compare_picard_newton_step_diagnostics.m`
- `be2_periodic/src/utils/BE2_make_newton_step_summary_case.m`
- `be2_periodic/src/utils/BE2_make_picard_newton_comparison_case.m`
- `be2_periodic/tests/fixtures/BE2_newton_step_summary_case_v1.mat`
- `be2_periodic/tests/fixtures/BE2_picard_newton_step_comparison_case_v1.mat`
- `be2_periodic/tests/test_BE2_newton_step_summary_fixture.m`
- `be2_periodic/tests/test_BE2_picard_newton_step_comparison.m`
- `be2_periodic/tests/test_BE2_step_summary_diagnostics.m`
- `be2_periodic/tests/test_BE2_smoke_step_comparison_no_fd_no_production.m`

## 3. Newton Step Summary Fixture Size

- `BE2_newton_step_summary_case_v1.mat`: 1194 bytes
- SHA256: `a07f7694633b8d60bdbc37c5f58896ad888bfa950650cbcc30465fbaac0a1ea6`
- Size is below the 100 KB target.

The comparison fixture is also small:

- `BE2_picard_newton_step_comparison_case_v1.mat`: 1312 bytes
- SHA256: `f2dece4dee4f6abf4e71486160f962ad39330861888ffe4fa6eae371f799d687`

## 4. Newton Step Summary Diagnostics

Fixture case: `newton_step_summary_v1`, `Nx=Ny=4`, `dt=1.0e-5`.

- Initial residual norm: `1.240443922852574e-05`
- Final residual norm: `3.511946059349733e-14`
- Residual reduction ratio: `2.831200987525114e-09`
- Newton iterations: `1`
- Accepted alpha history: `1`
- GMRES relres: `2.857607603864209e-09`
- Used analytic JVP: `true`
- Divergence before projection: `0.2341300411595576`
- Divergence after projection: `7.880413756961026e-09`
- Divergence reduction ratio: `7.880413756961026e-09`
- Pressure mean: `4.263256414560601e-13`
- q min lambda: `-0.02294973041960676`
- q max lambda: `0.01997956062450655`
- q distance to lower bound: `0.3103836029137266`
- q distance to upper bound: `0.6466871060421601`
- q admissible: `true`
- q close to boundary: `false`
- State shift ok: `true`

## 5. Picard vs Newton Comparison

Fixture case: `picard_newton_step_comparison_v1`, same input as the Newton summary fixture.

Picard smoke step:

- Initial residual norm: `1.240443922852574e-05`
- Final residual norm: `2.080943772672210e-06`
- Residual reduction ratio: `0.1677579884374611`
- Iterations: `8`
- Reason: `max_iter_reached`
- q admissible: `true`
- Projected divergence small: `true`
- Pressure mean small: `true`

Newton smoke step:

- Initial residual norm: `1.240443922852574e-05`
- Final residual norm: `3.511946059349733e-14`
- Residual reduction ratio: `2.831200987525114e-09`
- Iterations: `1`
- Reason: `residual_tolerance`
- GMRES relres: `2.857607603864209e-09`
- Used analytic JVP: `true`
- q admissible: `true`
- Projected divergence small: `true`
- Pressure mean small: `true`

Comparison flags:

- `newton_better_residual = true`
- `both_projected_div_small = true`
- `both_q_admissible = true`
- `both_pressure_mean_small = true`

## 6. Step Summary Diagnostics

`BE2_step_summary_fixture` extracts stable high-level diagnostics from smoke stepper output without saving full trajectories. It records residual norms, iteration counts, accepted alpha/GMRES histories, projection divergence, pressure mean, q eigenvalue margins, admissibility, boundary warning, state-shift status, and step acceptance.

Test result:

- All required fields present.
- All scalar and vector diagnostics finite.
- Pressure mean near zero: `4.263256414560601e-13`
- Divergence reduction ratio: `7.880413756961026e-09`
- q distance to lower bound: `0.3103836029137266`
- q distance to upper bound: `0.6466871060421601`
- State shift ok: `true`
- No mutation of the passed `state_new` or `step_info` was detected.

## 7. No-FD / No-Production Audit

Audit commands and tests confirmed:

- No forbidden finite-difference matvec/JVP patterns in `be2_periodic/src/diagnostics`, `src/jvp`, `src/residual`, or `src/solver`.
- No production Newton/stepper/trajectory files were added:
  - `BE2_step2_newton.m`
  - `BE2_run_newton_trajectory.m`
  - `BE2_time_integrator.m`
  - `BE2_newton_gmres_solve.m`
  - `BE2_run_trajectory.m`
- Newton smoke stepper remains explicitly smoke-only and uses `BE2_newton_smoke_solve` followed by `BE2_project_velocity_second_order`.
- GMRES correction path still uses analytic `op.apply`.
- Picard/Newton comparison diagnostic does not reimplement residual or JVP formulas.
- No Legendre/LGL derivative calls were found in `be2_periodic/src`.
- No legacy `../matlab/` file modified today was found.

## 8. Forbidden Files

Forbidden audit result:

- `forbidden_pattern_hit_count = 0`
- `forbidden_file_count = 0`
- `legendre_derivative_hit_count = 0`
- `legacy_recent_file_count = 0`

Existing Round 07/09/14 fixture hashes remained unchanged:

- `BE2_coupled_directional_audit_case_v1.mat`: `80bb3e6973f7d11d833592a7049abcaa0d72145db6e3c0f3174eeff61a0055a7`
- `BE2_picard_smoke_diagnostics_case_v1.mat`: `a305d560778ffb0a7ea2e81abec6491e212c601b88e60c52dbfaa84058b0e3df`
- `BE2_residual_projection_stress_case_v1.mat`: `76f416e2b720c9ef1c518a6abb2b06823ec35c1411245c4d8e268a30d26ac8ad`
- `BE2_residual_regression_case_v1.mat`: `ced39508124b5528a059ec7e68fbe41a2c8191cb079ecc51e292b738a6a5e2ca`
- `BE2_newton_smoke_diagnostics_case_v1.mat`: `de422ab9e40896ff91b0d568c8faf1beafa26567a3de9bbd3ecc2ee47f7cf451`
- `BE2_newton_projection_stress_diagnostics_case_v1.mat`: `320ef92c04d982360af68d376b740d413a0e572ce0afe594b46a539b9564b457`

## 9. Test Results

Commands run:

```matlab
startup_be2
run_all_tests_be2
```

Result:

- `Running 91 BE2 tests...`
- `All BE2 tests passed.`

New Round 17 tests included in the full run:

- `test_BE2_newton_step_summary_fixture`
- `test_BE2_picard_newton_step_comparison`
- `test_BE2_step_summary_diagnostics`
- `test_BE2_smoke_step_comparison_no_fd_no_production`

## 10. Uncertainties

- The workspace is not a git repository, so modified/new file status was audited by filesystem listing, fixture hashes, and direct source scans rather than `git status`.
- The comparison fixture is deterministic on this MATLAB environment. Cross-machine differences are expected to be negligible because it stores only high-level scalar diagnostics, but the tests use finite tolerances for numeric fields.

## 11. Next Suggestions

- Add a production-readiness checklist that separates smoke steppers from any future production stepper API.
- When production Newton-GMRES is eventually allowed, reuse the existing high-level summaries to compare smoke and production diagnostics without changing residual/JVP fixtures.
