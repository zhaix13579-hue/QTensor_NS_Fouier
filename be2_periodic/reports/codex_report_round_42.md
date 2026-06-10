# Codex Report Round 42

Date: 2026-06-09

Round 42 goal: run and archive a capped manual `n=32` periodic smoke case, extend the bounded long-run evidence, read multi-round saved artifacts without rerunning them, and generate a production-candidate evidence archive.

The solver status remains:

```text
periodic_solver_status = production_candidate_periodic_solver
production_validated = false
pressure_diagnostic_only = true
```

This remains a production-candidate workflow. It is not a fully production-validated solver.

## 1. Modified Files

No pre-existing residual, JVP, startup, closure, or original MATLAB formula file was modified.

Round 42 changes were limited to new archive/runner/export/status/report helper files, docs, examples, tests, and generated artifacts. One implementation fix was made inside the new multi-round status reader so nested archive structs in `round42_results.mat` are skipped as nested data rather than converted to status strings.

## 2. New Files

Docs:

- `docs/N32_MANUAL_RUN_ARCHIVE_PROTOCOL.md`
- `docs/EXTENDED_BOUNDED_LONG_RUN_PROTOCOL.md`
- `docs/PRODUCTION_CANDIDATE_EVIDENCE_ARCHIVE.md`
- `docs/MULTI_ROUND_ARTIFACT_STATUS_READER.md`

Solver / validation helpers:

- `src/solver/BE2_run_periodic_n32_archive_case.m`
- `src/solver/BE2_run_periodic_extended_bounded_long_case.m`
- `src/solver/BE2_periodic_multi_round_status_from_artifacts.m`
- `src/solver/BE2_periodic_production_candidate_evidence_archive.m`
- `src/solver/BE2_export_periodic_n32_and_longrun_summary.m`
- `src/solver/BE2_periodic_round42_summary.m`

Examples:

- `examples/run_BE2_periodic_n32_archive_case.m`
- `examples/run_BE2_periodic_extended_bounded_long_case.m`
- `examples/run_BE2_periodic_production_candidate_archive.m`

Tests:

- `tests/test_BE2_run_periodic_n32_archive_case_smoke.m`
- `tests/test_BE2_run_periodic_extended_bounded_long_case.m`
- `tests/test_BE2_periodic_multi_round_status_from_artifacts.m`
- `tests/test_BE2_periodic_production_candidate_evidence_archive.m`
- `tests/test_BE2_export_periodic_n32_and_longrun_summary.m`
- `tests/test_BE2_round42_no_formula_change.m`

Generated artifacts:

- `reports/round42_results.mat`
- `reports/periodic_solver_round42_summary.md`
- `reports/periodic_solver_multi_round_status_round42.md`
- `reports/periodic_solver_production_candidate_evidence_round42.md`
- `reports/periodic_solver_production_candidate_evidence_round42.mat`
- `reports/periodic_solver_runs/round42_n32_archive_case.mat`
- `reports/periodic_solver_runs/round42_extended_bounded_long.mat`
- `reports/round42/n32_summary.csv`
- `reports/round42/n32_summary.md`
- `reports/round42/extended_longrun_summary.csv`
- `reports/round42/extended_longrun_summary.md`
- `reports/round42/combined_round42_summary.csv`
- `reports/round42/combined_round42_summary.md`
- `reports/round42/n32_archive_case_summary.md`
- `reports/round42/extended_bounded_long_summary.md`

## 3. N32 Archive Case Status

Formal artifact run:

```matlab
case32 = BE2_run_periodic_n32_archive_case(struct( ...
    'Nx', 32, 'Ny', 32, ...
    'num_steps', 4, ...
    'initial_case', 'case_03_mixed_qv_smooth', ...
    'save_lightweight', true, ...
    'save_restart_history', true, ...
    'output_stride', 1, ...
    'runtime_cap_seconds', 900, ...
    'output_basename', 'round42_n32_archive_case'));
```

Result:

```text
status = completed
success = 1
reason = completed
conclusion = n32_bounded_smoke_completed
num_steps_completed = 4
runtime_total = 64.87549016666667
max_div_after_projection = 2.631869009132408e-10
min_q_margin = 0.3085149523233015
max_closure_iter = 8
max_closure_grad_norm = 9.181477891479992e-07
closure_failure_count = 0
newton_failure_count = 0
max_newton_iterations = 2
max_gmres_iterations = 16
threshold_pass = 1
```

The n32 run completed before the runtime cap. It did not require threshold relaxation.

## 4. Extended Bounded Long-Run Result

Formal artifact run:

```matlab
long2 = BE2_run_periodic_extended_bounded_long_case(struct( ...
    'Nx', 8, 'Ny', 8, ...
    'num_steps', 32, ...
    'initial_case', 'case_03_mixed_qv_smooth', ...
    'save_lightweight', true, ...
    'save_restart_history', true, ...
    'output_stride', 4, ...
    'runtime_cap_seconds', 600, ...
    'output_basename', 'round42_extended_bounded_long'));
```

Result:

```text
success = 1
reason = completed
conclusion = extended_bounded_long_run_passed
num_steps_completed = 32
runtime_total = 46.08447541666666
max_div_after_projection = 3.800380353740062e-07
min_q_margin = 0.3051008366830907
max_closure_iter = 9
max_closure_grad_norm = 9.961953784023481e-07
closure_failure_count = 0
newton_failure_count = 0
max_newton_iterations = 2
max_gmres_iterations = 9
threshold_pass = 1
```

This extends the Round 41 `Nx=Ny=8` long-run from 12 to 32 steps under a runtime cap.

## 5. Multi-Round Status Reader

Generated:

```text
reports/periodic_solver_multi_round_status_round42.md
```

Saved-artifact summary:

```text
source_file_count = 26
success_count = 35
failure_count = 0
runtime_cap_count = 0
max_div_after_projection = 7.25737825230621e-07
min_q_margin = 0.09639730366722291
closure_failure_count = 0
newton_failure_count = 0
n4_status = passed
n8_status = passed
n16_status = passed
n32_status = completed
restart_status = passed
multi_restart_status = passed
stress_matrix_status = passed
long_run_status = passed
production_candidate_periodic_solver = true
production_validated = false
pressure_diagnostic_only = true
```

The reader summarizes saved MAT/CSV/MD artifacts only; it does not rerun solver cases.

## 6. Production-Candidate Evidence Archive

Generated:

```text
reports/periodic_solver_production_candidate_evidence_round42.md
reports/periodic_solver_production_candidate_evidence_round42.mat
```

Evidence summary:

```text
l2_verification_status = available
closure_bfgs_linesearch_locked = 1
bounded_smoke_status = passed
n16_status = passed
n32_status = completed
restart_status = passed
multi_restart_status = passed
stress_matrix_status = passed
long_run_status = passed
production_candidate_periodic_solver = 1
production_validated = 0
pressure_diagnostic_only = 1
```

Archive wording keeps the intended maturity boundary:

```text
The periodic BE2 solver is a production-candidate workflow with controlled L2
manufactured verification, MATLAB BFGS+LineSearch closure, bounded smoke,
restart-chain, compact parameter, and stress-matrix evidence. It remains not
fully production-validated because true long-time, true large-grid, broad
parameter, and Dirichlet/LGL validations remain outside the completed scope.
```

## 7. N32 + Long-Run Exports

Generated:

```text
reports/round42/n32_summary.csv
reports/round42/n32_summary.md
reports/round42/extended_longrun_summary.csv
reports/round42/extended_longrun_summary.md
reports/round42/combined_round42_summary.csv
reports/round42/combined_round42_summary.md
```

Combined export rows:

| case_name | Nx | Ny | num_steps_requested | num_steps_completed | success | reason | conclusion | runtime_total | max_div_after_projection | min_q_margin | max_closure_iter | max_closure_grad_norm | closure_failure_count | newton_failure_count | max_newton_iterations | max_gmres_iterations | threshold_pass |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| round42_n32_archive_case | 32 | 32 | 4 | 4 | 1 | completed | n32_bounded_smoke_completed | 64.87549016666667 | 2.631869009132408e-10 | 0.3085149523233015 | 8 | 9.181477891479992e-07 | 0 | 0 | 2 | 16 | 1 |
| round42_extended_bounded_long | 8 | 8 | 32 | 32 | 1 | completed | extended_bounded_long_run_passed | 46.08447541666666 | 3.800380353740062e-07 | 0.3051008366830907 | 9 | 9.961953784023481e-07 | 0 | 0 | 2 | 9 | 1 |

Export policy:

- pressure is marked diagnostic-only;
- no heavy closure blocks are exported;
- no dense JVP matrices are exported;
- no Krylov vectors are exported;
- incomplete/capped runs would include their explicit reason.

## 8. Pressure Diagnostic-Only Confirmation

Pressure remains diagnostic-only:

- `case32`, `long2`, `status`, `archive`, and export structs mark `pressure_diagnostic_only = true`;
- pressure is not included in primary q/v combined pass/fail;
- exported summaries state pressure diagnostic-only;
- no pressure threshold controls the n32 or extended long-run pass/fail.

## 9. No-Formula-Change Audit

`test_BE2_round42_no_formula_change` passed:

```text
checked_new_file_count = 13
checked_source_file_count = 6
residual_mutation_inf = 0
jvp_mutation_inf = 0
startup_jvp_relative_error = 2.669846050712986e-11
round41_production_validated = 0
bfgs_same = 1
linesearch_same = 1
quasi_entropy4_same = 1
production_validated = 0
forbidden_path_touched = 0
```

Round 42 `checkcode` result for the 6 new helpers and 6 new tests:

```text
CHECKCODE_TOTAL = 0
```

Static forbidden-pattern scan over new Round 42 helper/doc/example files found no production finite-difference JVP, no residual-differencing matvec, no `be_legendre` path, no `../matlab` path, and no fully-production-validated claim.

## 10. Forbidden Files / Paths Status

Not touched:

- Round 04/05/06 second-order residual formulas;
- Round 10/11 analytic JVP formulas;
- full-parameter startup residual/JVP formulas;
- closure BFGS + LineSearch math path;
- `../matlab`;
- Dirichlet/LGL second-order path.

Not added:

- finite-difference production JVP;
- residual-differencing production matvec;
- pressure-in-primary-q/v acceptance;
- fully-production-validated claim.

## 11. Test Results

Target Round 42 tests:

```text
test_BE2_run_periodic_n32_archive_case_smoke: PASS
test_BE2_run_periodic_extended_bounded_long_case: PASS
test_BE2_periodic_multi_round_status_from_artifacts: PASS
test_BE2_periodic_production_candidate_evidence_archive: PASS
test_BE2_export_periodic_n32_and_longrun_summary: PASS
test_BE2_round42_no_formula_change: PASS
```

Full suite:

```text
Running 238 BE2 tests...
All BE2 tests passed.
TEST_COUNT = 238
FAILURE_COUNT = 0
```

## 12. Uncertainties

- The n32 run is a bounded 4-step smoke case, not a large-grid production validation campaign.
- The extended long-run is still capped and bounded; it is not true long-time validation.
- Multi-round status aggregation counts evidence rows from saved artifacts, so `success_count` is row-level rather than one-per-source-file.
- Broad parameter validation and Dirichlet/LGL validation remain outside this round.

## 13. Next-Round Suggestions

1. If more runtime is acceptable, run a capped `n=32` case with more than 4 steps and archive cap/completion status.
2. Extend the `Nx=Ny=8` bounded long-run beyond 32 steps under a larger runtime cap.
3. Add a controlled `Nx=Ny=16` medium-grid long-run bridge before attempting broader n32 long-run sweeps.
4. Keep pressure diagnostic-only unless a separate pressure-validation acceptance policy is explicitly introduced.

Round 42 completion state:

```text
periodic BE2 solver is an archived production-candidate workflow with L2
verification, bounded smoke, n16/n32 support, restart-chain, stress-matrix,
and extended bounded long-run evidence.
```
