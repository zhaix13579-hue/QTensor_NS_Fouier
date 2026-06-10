# Codex Report Round 43

Date: 2026-06-09

Round 43 goal: add a medium-grid bounded long-run bridge for the periodic BE2 production-candidate solver, including an `Nx=Ny=16` bounded long run, an `Nx=Ny=32` capped extended smoke run, cross-grid diagnostics trend export, and an updated production-candidate evidence archive.

The solver status remains:

```text
periodic_solver_status = production_candidate_periodic_solver
production_validated = false
pressure_diagnostic_only = true
```

This is a medium-grid-bounded, diagnostics-exportable, restart-chain-tested, stress-matrix-tested production-candidate workflow. It is not a fully production-validated solver.

## 1. Modified Files

No pre-existing second-order residual, analytic JVP, startup residual/JVP, closure BFGS, closure LineSearch, original MATLAB, Dirichlet/LGL, or pressure-primary-norm formula file was modified for Round 43.

Round 43 work was limited to bounded-run wrappers, diagnostics/status/export helpers, documentation, examples, tests, and generated reports/artifacts.

Git status could not be used in this checkout because `/Users/haixin/Desktop/project_root` is not currently detected as a git repository by `git status`.

## 2. New Round 43 Files

Docs:

- `docs/MEDIUM_GRID_LONG_RUN_BRIDGE_PROTOCOL.md`
- `docs/N16_BOUNDED_LONG_RUN_PROTOCOL.md`
- `docs/N32_CAPPED_EXTENDED_SMOKE_PROTOCOL.md`
- `docs/CROSS_GRID_DIAGNOSTIC_TREND_SPEC.md`
- `docs/ROUND43_PRODUCTION_CANDIDATE_EVIDENCE_UPDATE.md`

Solver / validation helpers:

- `src/solver/BE2_run_periodic_n16_bounded_long_case.m`
- `src/solver/BE2_run_periodic_n32_capped_extended_case.m`
- `src/solver/BE2_periodic_cross_grid_diagnostics_summary.m`
- `src/solver/BE2_periodic_round43_evidence_update.m`
- `src/solver/BE2_export_periodic_medium_grid_summary.m`
- `src/solver/BE2_periodic_round43_summary.m`

Examples:

- `examples/run_BE2_periodic_n16_bounded_long_case.m`
- `examples/run_BE2_periodic_n32_capped_extended_case.m`
- `examples/run_BE2_periodic_cross_grid_summary.m`

Tests:

- `tests/test_BE2_run_periodic_n16_bounded_long_case.m`
- `tests/test_BE2_run_periodic_n32_capped_extended_case_smoke.m`
- `tests/test_BE2_periodic_cross_grid_diagnostics_summary.m`
- `tests/test_BE2_periodic_round43_evidence_update.m`
- `tests/test_BE2_export_periodic_medium_grid_summary.m`
- `tests/test_BE2_round43_no_formula_change.m`

## 3. Generated Artifacts

- `reports/round43_results.mat`
- `reports/periodic_solver_round43_summary.md`
- `reports/periodic_solver_round43_evidence_update.md`
- `reports/periodic_solver_round43_evidence_update.mat`
- `reports/periodic_solver_runs/round43_n16_bounded_long.mat`
- `reports/periodic_solver_runs/round43_n32_capped_extended.mat`
- `reports/round43/n16_bounded_long_summary.csv`
- `reports/round43/n16_bounded_long_summary.md`
- `reports/round43/n16_bounded_long_case_summary.md`
- `reports/round43/n32_capped_extended_summary.csv`
- `reports/round43/n32_capped_extended_summary.md`
- `reports/round43/cross_grid_diagnostics_summary.csv`
- `reports/round43/cross_grid_diagnostics_summary.md`
- `reports/round43/combined_round43_summary.csv`
- `reports/round43/combined_round43_summary.md`

The medium-grid exports are lightweight summaries only. They do not export heavy closure blocks, dense JVP matrices, or Krylov vectors.

## 4. N16 Bounded Long-Run Result

Formal artifact:

```text
reports/periodic_solver_runs/round43_n16_bounded_long.mat
```

Result:

```text
Nx = 16
Ny = 16
status = completed
success = 1
reason = completed
conclusion = n16_bounded_long_run_passed
num_steps_requested = 32
num_steps_completed = 32
runtime_total = 175.0714954166667
runtime_per_step = 5.470984231770833
max_div_after_projection = 1.113374472662418e-10
min_q_margin = 0.3050145434124683
max_closure_iter = 9
max_closure_grad_norm = 9.96196019613256e-07
closure_failure_count = 0
newton_failure_count = 0
max_newton_iterations = 2
max_gmres_iterations = 11
threshold_pass = 1
```

The run completed all requested steps before the runtime cap and did not require any threshold relaxation.

## 5. N32 Capped Extended Smoke Result

Formal artifact:

```text
reports/periodic_solver_runs/round43_n32_capped_extended.mat
```

Result:

```text
Nx = 32
Ny = 32
status = completed
success = 1
reason = completed
conclusion = n32_capped_extended_completed
num_steps_requested = 8
num_steps_completed = 8
runtime_total = 149.5719940833333
runtime_per_step = 18.69649926041667
max_div_after_projection = 3.589812015135285e-10
min_q_margin = 0.3080340212116595
max_closure_iter = 8
max_closure_grad_norm = 9.181477891479992e-07
closure_failure_count = 0
newton_failure_count = 0
max_newton_iterations = 2
max_gmres_iterations = 16
threshold_pass = 1
```

The run completed all requested capped smoke steps before the runtime cap. It remains an extended bounded smoke, not a true large-grid long-time validation.

## 6. Cross-Grid Diagnostics Trend

Generated:

```text
reports/round43/cross_grid_diagnostics_summary.csv
reports/round43/cross_grid_diagnostics_summary.md
```

Trend conclusion:

```text
cross_grid_diagnostics_stable_in_bounded_runs
```

Compared rows:

| case | grid | steps | runtime_per_step | max_div_after_projection | min_q_margin | max_closure_iter | max_gmres_iterations | failures |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Round 42 extended bounded long | 8x8 | 32 | 1.440139856770833 | 3.800380353740062e-07 | 0.3051008366830907 | 9 | 9 | closure 0, Newton 0 |
| Round 43 n16 bounded long | 16x16 | 32 | 5.470984231770833 | 1.113374472662418e-10 | 0.3050145434124683 | 9 | 11 | closure 0, Newton 0 |
| Round 42 n32 archive smoke | 32x32 | 4 | 16.21887254166667 | 2.631869009132408e-10 | 0.3085149523233015 | 8 | 16 | closure 0, Newton 0 |
| Round 43 n32 capped extended | 32x32 | 8 | 18.69649926041667 | 3.589812015135285e-10 | 0.3080340212116595 | 8 | 16 | closure 0, Newton 0 |

Runtime per step increases with grid size as expected. Projection divergence remains below bounded thresholds, q-margin remains positive, and closure/Newton failure counts remain zero across the compared bounded runs.

This trend is not a spatial convergence experiment and not a large-grid production validation.

## 7. Evidence Archive Update

Generated:

```text
reports/periodic_solver_round43_evidence_update.md
reports/periodic_solver_round43_evidence_update.mat
```

Archive fields:

```text
n8_extended_long_run_status = extended_bounded_long_run_passed
n16_bounded_long_run_status = completed
n32_archive_status = completed
n32_capped_extended_status = completed
cross_grid_trend_status = cross_grid_diagnostics_stable_in_bounded_runs
production_candidate_periodic_solver = 1
production_validated = 0
pressure_diagnostic_only = 1
```

The archive wording keeps the maturity boundary: the periodic BE2 solver remains a production-candidate workflow with L2 manufactured verification, MATLAB BFGS+LineSearch closure, bounded n8/n16/n32 evidence, restart-chain, stress-matrix, and extended bounded long-run evidence. It remains not fully production-validated because true long-time, true large-grid, broad parameter, and Dirichlet/LGL validations remain outside the completed scope.

## 8. Medium-Grid Exports

Generated:

```text
reports/round43/n16_bounded_long_summary.csv
reports/round43/n16_bounded_long_summary.md
reports/round43/n32_capped_extended_summary.csv
reports/round43/n32_capped_extended_summary.md
reports/round43/cross_grid_diagnostics_summary.csv
reports/round43/cross_grid_diagnostics_summary.md
reports/round43/combined_round43_summary.csv
reports/round43/combined_round43_summary.md
```

Required exported fields are present:

```text
case_name
Nx
Ny
num_steps_requested
num_steps_completed
success
reason
conclusion
runtime_total
runtime_per_step
max_div_after_projection
min_q_margin
max_closure_iter
max_closure_grad_norm
closure_failure_count
newton_failure_count
max_newton_iterations
max_gmres_iterations
threshold_pass
```

`combined_round43_summary.csv` contains the two primary Round 43 rows followed by the four cross-grid trend rows, so the Round 43 n16 and n32 cases appear once as primary rows and again inside the trend block.

## 9. Pressure Diagnostic-Only Confirmation

Pressure remains diagnostic-only:

```text
pressure_diagnostic_only = true
```

Pressure error is not included in the primary q/v combined norm. Round 43 did not change the pressure policy.

## 10. No-Formula-Change Audit

`tests/test_BE2_round43_no_formula_change.m` passed inside the full test suite.

Audit result:

```text
checked_new_file_count = 14
checked_source_file_count = 6
residual_mutation_inf = 0
jvp_mutation_inf = 0
startup_jvp_relative_error = 2.669846050712986e-11
round42_production_validated = 0
bfgs_same = 1
linesearch_same = 1
quasi_entropy4_same = 1
production_validated = 0
forbidden_path_touched = 0
```

Confirmed unchanged / not introduced:

- Round 04/05/06 second-order residual formulas were not modified.
- Round 10/11 analytic JVP formulas were not modified.
- Full-parameter startup residual/JVP formulas were not modified.
- Closure BFGS + LineSearch math was not modified.
- No finite-difference production JVP or residual-differencing matvec was added.
- No Dirichlet/LGL second-order path was added or touched.
- `../matlab` was not touched.
- No fully-production-validated claim was introduced.

## 11. Full Test Suite

Command:

```matlab
cd('/Users/haixin/Desktop/project_root/be2_periodic');
startup_be2;
results = run_all_tests_be2();
```

Result from the full suite:

```text
Running 244 BE2 tests...
All BE2 tests passed.
TEST_COUNT = 244
FAILURE_COUNT = 0
```

Round 43 increased the suite from Round 42's 238 tests to 244 tests.

## 12. Uncertainties / Remaining Limits

- The cross-grid diagnostics trend is bounded evidence only; it is not spatial convergence validation.
- The `n=32` run is a capped extended smoke, not a true large-grid long-time run.
- True long-time validation remains outside Round 43.
- True large-grid validation remains outside Round 43.
- Broad parameter validation remains outside Round 43.
- Dirichlet/LGL validation remains outside Round 43.
- Velocity convergence remains reference-limited in existing smoke diagnostics; that issue was not part of Round 43's medium-grid bounded bridge.

## 13. Suggested Next Round

- Add a bounded, resumable `n=32` longer run protocol with explicit progress and runtime caps, still without making a production-validation claim.
- Add a saved-artifact trend reader that compares multiple `n=32` capped runs over time without rerunning them.
- Add a runtime-scaling report separating closure, Newton, GMRES, projection, and export time for medium-grid cases.
- Keep pressure diagnostic-only and keep `production_validated = false` until true long-time, true large-grid, broad-parameter, and Dirichlet/LGL validations are completed.
