# Codex Report Round 09

## 1. Modified Files

- `be2_periodic/src/solver/BE2_picard_smoke_solve.m`
- `be2_periodic/src/solver/BE2_step2_picard_smoke.m`

The Picard update formula was not changed.  `BE2_picard_smoke_solve.m` only
had a comment adjusted to avoid a false production finite-difference audit
hit.  `BE2_step2_picard_smoke.m` fixed an `opts` forwarding bug
(`nargin < 9` to `nargin < 8`) so the stepper respects caller-supplied smoke
solver options.

## 2. Added Files

- `be2_periodic/docs/RESIDUAL_MONITOR_AND_JVP_AUDIT_SPEC.md`
- `be2_periodic/src/diagnostics/BE2_residual_monitor_init.m`
- `be2_periodic/src/diagnostics/BE2_residual_monitor_update.m`
- `be2_periodic/src/diagnostics/BE2_residual_monitor_summary.m`
- `be2_periodic/src/utils/BE2_make_solver_diagnostic_case.m`
- `be2_periodic/src/utils/BE2_make_directional_audit_case.m`
- `be2_periodic/tests/fixtures/BE2_picard_smoke_diagnostics_case_v1.mat`
- `be2_periodic/tests/fixtures/BE2_coupled_directional_audit_case_v1.mat`
- `be2_periodic/tests/test_BE2_residual_monitor.m`
- `be2_periodic/tests/test_BE2_picard_smoke_diagnostics_fixture.m`
- `be2_periodic/tests/test_BE2_coupled_directional_audit_fixture.m`
- `be2_periodic/tests/test_BE2_directional_audit_no_production_fd.m`
- `be2_periodic/reports/codex_report_round_09.md`

## 3. Residual Monitor Fields

The solver-independent monitor records:

- `iterations`
- `residual_norms`
- `relative_residuals`
- `RQ_norms`
- `Rv_norms`
- `alpha_history`
- `projection_count_history`
- `max_projection_correction_history`
- `q_min_lambda_history`
- `q_max_lambda_history`
- `q_num_violations_history`
- `div_before_projection_history`
- `div_after_projection_history`
- `nonfinite_residual_history`
- `reason`
- `converged`

`test_BE2_residual_monitor` passed:

- records: `2`
- initial residual norm: `840.9898929238092`
- final residual norm: `420.4949464619046`
- minimum residual norm: `420.4949464619046`
- residual reduction ratio: `0.5`
- NaN residual marked: `1`
- input mutation infinity norm: `0`

## 4. Picard Diagnostics Fixture

Fixture:

- `be2_periodic/tests/fixtures/BE2_picard_smoke_diagnostics_case_v1.mat`
- size: `941` bytes
- sha256: `a305d560778ffb0a7ea2e81abec6491e212c601b88e60c52dbfaa84058b0e3df`

Key diagnostics:

- initial residual norm: `1.356384725191307e-05`
- final residual norm: `8.998388855352588e-06`
- residual reduction ratio: `0.6634097751346648`
- iterations: `8`
- converged: `0`
- min alpha: `1`
- final q min lambda: `-0.02295112503274673`
- final q max lambda: `0.01998079296178212`
- divergence reduction ratio: `1.137242035101632e-08`
- pressure mean: `4.547473508864641e-13`

`test_BE2_picard_smoke_diagnostics_fixture` re-ran the same small case and
matched fixture diagnostics with max diagnostic error `0`.  The fixture was
not rewritten by the test.

## 5. Directional Audit Fixture

Fixture:

- `be2_periodic/tests/fixtures/BE2_coupled_directional_audit_case_v1.mat`
- size: `6351` bytes
- sha256: `80bb3e6973f7d11d833592a7049abcaa0d72145db6e3c0f3174eeff61a0055a7`

Key diagnostics:

- `R_base_norm`: `0.05196063015114649`
- `dU_norm`: `1`
- `R_base` comparison absolute error: `0`
- `R_base` comparison relative error: `0`
- stored directional derivative comparison absolute error: `0`
- stored directional derivative comparison relative error: `0`

## 6. Directional Audit eps And Stability

Centered-difference eps list:

```text
[1e-4, 3e-5, 1e-5, 3e-6]
```

Saved convergence/stability diagnostics:

- fixture `fd_convergence_ratios`: `[0.45039794, 0.31817062]`
- pairwise relative differences from re-run:
  `[1.1125759e-12, 2.4702065e-12, 7.7637794e-12]`

The pairwise differences are at a small numerical plateau for this closure
case rather than showing a clean asymptotic sequence.  The test therefore
checks stability and fixture agreement, not a strict monotone decrease.

## 7. q Admissibility For Directional Perturbations

For every fixture epsilon, both

```text
U_base + eps*dU
U_base - eps*dU
```

were checked for q-field physical admissibility.  The reported admissibility
error is `0`, with no NaN/Inf in the re-computed residuals or directional
derivatives.

## 8. No-Production-Finite-Difference Audit

`test_BE2_directional_audit_no_production_fd` passed:

- production forbidden hit count: `0`
- utility contains centered-difference audit helper: `1`
- test contains centered-difference audit helper: `1`

The centered-difference audit appears only in:

- `be2_periodic/src/utils/BE2_make_directional_audit_case.m`
- `be2_periodic/tests/test_BE2_coupled_directional_audit_fixture.m`

It does not appear in `src/solver`, `src/residual`, or `src/diagnostics`, and
is not used as a production solver matvec or production coupled JVP.

## 9. Forbidden File Audit

- No files under `matlab/` were modified.
- Round 04/05/06 residual formulas were not modified.
- Round 07 residual fixtures were not modified.  Their hashes remain:
  - `BE2_residual_projection_stress_case_v1.mat`:
    `76f416e2b720c9ef1c518a6abb2b06823ec35c1411245c4d8e268a30d26ac8ad`
  - `BE2_residual_regression_case_v1.mat`:
    `ced39508124b5528a059ec7e68fbe41a2c8191cb079ecc51e292b738a6a5e2ca`
- No Newton or GMRES files were added.
- No production coupled JVP was added.
- Existing JVP files remain only the Round 02 chemistry/quadrature analytic
  JVPs.
- No Legendre/LGL derivative calls were introduced under `be2_periodic/src`.
- q/v shape conventions and coupled unknown packing order were not changed.

## 10. Full Test Result

Executed:

```matlab
startup_be2
run_all_tests_be2
```

Result: all `51` BE2 tests passed.

## 11. Uncertainties

The centered-difference directional audit is a regression baseline for future
analytic coupled JVP work.  Because the fixture includes closure evaluation,
the finite-epsilon differences are already near a small numerical plateau for
the chosen eps list.  This is acceptable for a stability/audit fixture, but a
future analytic JVP should be validated with multiple cases and possibly a
larger-amplitude smooth direction if a cleaner asymptotic range is needed.

## 12. Next Round Suggestions

- Add an analytic coupled JVP skeleton only after agreeing on all local-term
  derivative formulas.
- Reuse `BE2_residual_monitor_*` from both Picard smoke and any future Newton
  driver instead of duplicating convergence bookkeeping.
- Keep the directional audit fixture fixed while adding analytic JVP code, so
  JVP changes can be compared against a stable residual-response baseline.
