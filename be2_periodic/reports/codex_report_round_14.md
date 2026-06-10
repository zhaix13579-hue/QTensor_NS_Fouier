# Codex Report Round 14

## 1. Modified Files

- `be2_periodic/src/config/BE2_default_options.m`
  - Added `opts.q_boundary_warning_margin = 1e-3`.
- `be2_periodic/src/diagnostics/BE2_residual_monitor_init.m`
  - Added q boundary-distance history fields.
- `be2_periodic/src/diagnostics/BE2_residual_monitor_update.m`
  - Records q lower/upper boundary-distance diagnostics.
- `be2_periodic/src/solver/BE2_newton_smoke_solve.m`
  - Adds q boundary-distance histories to `solve_info`.

## 2. Added Files

- `be2_periodic/docs/NEWTON_DIAGNOSTICS_AND_SCALING_SPEC.md`
- `be2_periodic/src/diagnostics/BE2_operator_scaling_diagnostics.m`
- `be2_periodic/src/diagnostics/BE2_newton_smoke_diagnostics_summary.m`
- `be2_periodic/src/diagnostics/BE2_q_margin_diagnostics.m`
- `be2_periodic/src/utils/BE2_make_newton_smoke_diagnostic_case.m`
- `be2_periodic/tests/fixtures/BE2_newton_smoke_diagnostics_case_v1.mat`
- `be2_periodic/tests/fixtures/BE2_newton_projection_stress_diagnostics_case_v1.mat`
- `be2_periodic/tests/test_BE2_operator_scaling_diagnostics.m`
- `be2_periodic/tests/test_BE2_newton_smoke_diagnostics_fixture.m`
- `be2_periodic/tests/test_BE2_newton_projection_stress_diagnostics_fixture.m`
- `be2_periodic/tests/test_BE2_q_margin_diagnostics.m`
- `be2_periodic/tests/test_BE2_newton_diagnostics_no_fd_or_stepper.m`
- `be2_periodic/reports/codex_report_round_14.md`

## 3. Fixture File Sizes

- `BE2_newton_smoke_diagnostics_case_v1.mat`: `1178` bytes
- `BE2_newton_projection_stress_diagnostics_case_v1.mat`: `1304` bytes

Both are well below 100 KB and store only high-level diagnostics, not full
state trajectories.

## 4. Smooth Newton Fixture Diagnostics

`test_BE2_newton_smoke_diagnostics_fixture` passed:

- fixture size: `1178` bytes
- initial residual norm: `1.240443922852574e-05`
- final residual norm: `3.511946059349733e-14`
- residual reduction ratio: `2.831200987525114e-09`
- iterations: `1`
- converged: `true`
- GMRES relres: `2.857607603864209e-09`
- final distance to lower q bound: `0.3103836029137266`
- final distance to upper q bound: `0.6466871060421601`
- `used_analytic_jvp`: `true`

The test reloads the fixture, reruns the generator, compares high-level
diagnostics, and verifies the fixture file was not rewritten.

## 5. Projection-Stress Newton Fixture Diagnostics

`test_BE2_newton_projection_stress_diagnostics_fixture` passed:

- fixture size: `1304` bytes
- initial residual norm: `4.729539653669177`
- final residual norm: `1.311579526322736`
- residual reduction ratio: `0.277316530226195`
- iterations: `3`
- converged: `false`
- reason: `max_iter_reached`
- alpha history: `[0.5, 0.5, 0.0625]`
- GMRES relres:
  `[2.8666466e-07, 1.6758631e-08, 9.2499736e-07]`
- final distance to lower q bound: `0.0005941516307275685`
- final distance to upper q bound: `0.06273048965545136`
- qbar raw mutation error: `0`
- `used_analytic_jvp`: `true`

The q history remains admissible, but the final q is close to the lower
physical boundary by the `1e-3` warning margin.

## 6. q-Margin Diagnostics

`BE2_q_margin_diagnostics(q, opts)` reports:

- min/max eigenvalues;
- lower/upper bounds `-1/3` and `2/3`;
- distance to each bound;
- violation count;
- admissible flag;
- close-to-boundary warning flag.

`test_BE2_q_margin_diagnostics` passed:

- near-isotropic distance to lower bound: `0.3233333333333333`
- lower-close constructed distance: `0.0005000000000000004`
- upper-close constructed distance: `0.000500000000000056`
- out-of-range violation count: `16`
- projection-stress final min lambda: `-0.3327391817026057`
- projection-stress final max lambda: `0.6039361770112153`
- projection-stress final distance to lower bound:
  `0.0005941516307275685`
- projection-stress final distance to upper bound:
  `0.06273048965545136`
- projection-stress close-to-boundary flag: `true`

## 7. Operator Scaling Diagnostics

`BE2_operator_scaling_diagnostics(op, opts)` samples deterministic q-only,
v-only, and mixed directions through the Round 11 analytic matrix-free JVP
operator.  It estimates response scales only; it does not implement a
preconditioner or alter GMRES.

`test_BE2_operator_scaling_diagnostics` passed:

- operator size: `128`
- sample count: `3`
- `R_base_norm`: `0.05196063015114649`
- estimated operator norm: `1.150125124495555`
- estimated min response: `1.000443576168592`
- estimated condition indicator: `1.149615182597503`
- q-to-q response norm: `1.000443566270387`
- q-to-v response norm: `0.0001407309192306417`
- v-to-q response norm: `1.389880920231095e-05`
- v-to-v response norm: `1.150125124411574`
- operator mutation error: `0`

## 8. No-FD / No-Stepper Audit

`test_BE2_newton_diagnostics_no_fd_or_stepper` passed:

- forbidden numerical matvec pattern hit count: `0`
- forbidden production stepper/trajectory file count: `0`
- scaling diagnostics use `BE2_apply_jvp_operator_periodic`

Additional shell audit found no forbidden numerical-differencing patterns in:

- `be2_periodic/src/diagnostics`
- `be2_periodic/src/jvp`
- `be2_periodic/src/residual`
- `be2_periodic/src/solver`

No production Newton-GMRES solver, production stepper, or trajectory runner
was added.

## 9. Forbidden File Audit

- Round 04/05/06 residual formulas were not modified.
- Round 07/09 fixtures were not modified.  Existing fixture hashes remain:
  - `BE2_coupled_directional_audit_case_v1.mat`:
    `80bb3e6973f7d11d833592a7049abcaa0d72145db6e3c0f3174eeff61a0055a7`
  - `BE2_picard_smoke_diagnostics_case_v1.mat`:
    `a305d560778ffb0a7ea2e81abec6491e212c601b88e60c52dbfaa84058b0e3df`
  - `BE2_residual_projection_stress_case_v1.mat`:
    `76f416e2b720c9ef1c518a6abb2b06823ec35c1411245c4d8e268a30d26ac8ad`
  - `BE2_residual_regression_case_v1.mat`:
    `ced39508124b5528a059ec7e68fbe41a2c8191cb079ecc51e292b738a6a5e2ca`
- New Round 14 fixture hashes:
  - `BE2_newton_smoke_diagnostics_case_v1.mat`:
    `de422ab9e40896ff91b0d568c8faf1beafa26567a3de9bbd3ecc2ee47f7cf451`
  - `BE2_newton_projection_stress_diagnostics_case_v1.mat`:
    `320ef92c04d982360af68d376b740d413a0e572ce0afe594b46a539b9564b457`
- No files under `matlab/` were modified.
- No Dirichlet/LGL second-order path was added.
- q/v shape convention and coupled unknown packing order were not changed.

## 10. Full Test Result

Executed:

```matlab
startup_be2
run_all_tests_be2
```

Result: all `75` BE2 tests passed.

## 11. Uncertainties

The operator scaling diagnostics are sampled indicators, not spectral
estimates or preconditioner quality guarantees.  They are useful for tracking
gross q/v block scales before introducing actual preconditioning.

The projection-stress Newton smoke case remains admissible but close to the
lower q eigenvalue bound.  Future production code should treat this warning
margin as a solver diagnostic, not as an instruction to project the unknown.

## 12. Next Round Suggestions

- Add a scaling-aware GMRES diagnostic report that compares unscaled and
  manually scaled residual/JVP components without changing solver behavior.
- Add a Newton smoke diagnostics fixture for a slightly larger grid if runtime
  remains acceptable.
- Keep pressure projection and state shifting outside Newton smoke diagnostics
  until a production stepper is explicitly requested.
