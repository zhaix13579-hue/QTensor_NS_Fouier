# Codex Report Round 41

Date: 2026-06-09

Round 41 goal: capped bounded long-run / capped manual `n=32` support / representative stress-matrix validation for the current production-candidate periodic BE2 solver. This round is a bounded stability and diagnostics-validation round. It does not re-prove global long-time accuracy and does not claim a fully production-validated solver.

The solver status remains:

```text
periodic_solver_status = production_candidate_periodic_solver
production_validated = false
pressure_diagnostic_only = true
```

## 1. Modified Files

No pre-existing residual, JVP, startup, closure, or original MATLAB formula file was modified.

Round 41 implementation work was limited to new validation/orchestration/reporting helpers, examples, docs, tests, and generated reports. One static cleanup was made inside the new `src/solver/BE2_run_periodic_capped_long_smoke.m` helper to remove two stale Code Analyzer suppression comments; the executable statements were unchanged.

## 2. New Files

Docs:

- `docs/CAPPED_BOUNDED_LONG_RUN_PROTOCOL.md`
- `docs/N32_CAPPED_MANUAL_SMOKE_POLICY.md`
- `docs/STRESS_MATRIX_VALIDATION_SPEC.md`
- `docs/LONG_RUN_DIAGNOSTICS_SUMMARY_SPEC.md`
- `docs/RUNTIME_CAP_AND_PROGRESS_POLICY.md`

Solver / validation helpers:

- `src/solver/BE2_periodic_progress_logger.m`
- `src/solver/BE2_run_periodic_capped_long_smoke.m`
- `src/solver/BE2_periodic_long_run_diagnostics_summary.m`
- `src/solver/BE2_run_periodic_n32_capped_manual_smoke.m`
- `src/solver/BE2_periodic_stress_matrix_validation.m`
- `src/solver/BE2_export_periodic_long_run_summary.m`
- `src/solver/BE2_periodic_round41_summary.m`

Examples:

- `examples/run_BE2_periodic_capped_long_smoke.m`
- `examples/run_BE2_periodic_n32_capped_manual_smoke.m`
- `examples/run_BE2_periodic_stress_matrix_validation.m`

Tests:

- `tests/test_BE2_periodic_progress_logger.m`
- `tests/test_BE2_run_periodic_capped_long_smoke.m`
- `tests/test_BE2_periodic_stress_matrix_validation.m`
- `tests/test_BE2_periodic_long_run_diagnostics_summary.m`
- `tests/test_BE2_export_periodic_long_run_summary.m`
- `tests/test_BE2_round41_no_formula_change.m`

Generated artifacts:

- `reports/periodic_solver_round41_summary.md`
- `reports/round41_results.mat`
- `reports/periodic_solver_runs/round41_capped_long_run.mat`
- `reports/long_run/long_run_summary.csv`
- `reports/long_run/long_run_summary.md`
- `reports/long_run/long_run_diagnostics.csv`
- `reports/long_run/stress_matrix_summary.csv`
- `reports/long_run/stress_matrix_summary.md`

## 3. Capped Bounded Long-Run Result

Formal artifact run:

```matlab
longrun = BE2_run_periodic_capped_long_smoke(struct( ...
    'Nx', 8, 'Ny', 8, ...
    'num_steps', 12, ...
    'initial_case', 'case_03_mixed_qv_smooth', ...
    'save_lightweight', true, ...
    'save_restart_history', true, ...
    'output_stride', 2, ...
    'runtime_cap_seconds', 120, ...
    'output_basename', 'round41_capped_long_run'));
```

Result:

```text
success = 1
reason = completed
conclusion = bounded_long_run_passed
num_steps_completed = 12
runtime_total = 16.03113820833333
max_div_after_projection = 3.800380353740062e-07
min_q_margin = 0.3076700830154168
max_closure_iter = 8
max_closure_grad_norm = 8.971945933589268e-07
closure_failure_count = 0
newton_failure_count = 0
max_newton_iterations = 2
max_gmres_iterations = 9
max_residual_reduction_ratio = 3.090695152691648e-14
```

The run completed before the cap. Runtime cap behavior was separately tested with `runtime_cap_seconds = 0`, which returned:

```text
reason = runtime_cap_reached
conclusion = runtime_cap_reached
```

This is recorded as an incomplete safety stop, not a mathematical solver failure.

## 4. Manual / Capped N32 Status

Round 41 added:

```matlab
case32 = BE2_run_periodic_n32_capped_manual_smoke(opts)
```

Default formal status:

```text
n32_status = not_run_manual_only
success = 0
reason = not_run_manual_only
num_steps_completed = 0
runtime_total = 0
```

The `n=32` smoke is intentionally not part of the default full test suite. The helper supports explicit capped manual runs and maps completed, capped, and failed outcomes to clear status strings.

## 5. Stress Matrix Validation Result

Formal artifact run:

```matlab
matrix = BE2_periodic_stress_matrix_validation(struct( ...
    'Nx', 4, 'Ny', 4, ...
    'num_steps', 3, ...
    'runtime_cap_seconds', 120, ...
    'save_lightweight', false));
```

Summary:

```text
conclusion = bounded_stress_matrix_passed
case_count = 8
max_div_after_projection = 7.25737825230621e-07
min_q_margin = 0.09639730366722291
max_closure_iter = 12
max_closure_grad_norm = 8.389195913223367e-07
closure_reset_count = 307
closure_line_search_failure_count = 0
closure_failure_count = 0
newton_failure_count = 0
runtime_total = 7.901225583333333
```

Per-case summary:

| case | initial_condition | parameter_regime | newton_tolerance | success | conclusion | num_steps_completed | max_div_after_projection | min_q_margin | max_closure_iter | closure_reset_count |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| case_01 | baseline_mixed | default | default | 1 | bounded_long_run_passed | 3 | 1.5641984e-07 | 0.30948098 | 8 | 30 |
| case_02 | near_boundary_admissible_q | default | default | 1 | bounded_long_run_passed | 3 | 7.2573783e-07 | 0.096397304 | 12 | 64 |
| case_03 | stronger_velocity_vortex | default | default | 1 | bounded_long_run_passed | 3 | 2.2779099e-07 | 0.30916255 | 8 | 30 |
| case_04 | baseline_mixed | eta_half | default | 1 | bounded_long_run_passed | 3 | 1.5752726e-07 | 0.30948098 | 8 | 30 |
| case_05 | baseline_mixed | rho_s_half | default | 1 | bounded_long_run_passed | 3 | 3.1088052e-07 | 0.30948097 | 8 | 30 |
| case_06 | baseline_mixed | c_one_point_five | default | 1 | bounded_long_run_passed | 3 | 2.2064221e-07 | 0.309481 | 8 | 30 |
| case_07 | near_boundary_admissible_q | default | tighter | 1 | bounded_long_run_passed | 3 | 7.2573783e-07 | 0.096397304 | 12 | 64 |
| case_08 | stronger_velocity_vortex | c_one_point_five | default | 1 | bounded_long_run_passed | 3 | 3.2738894e-07 | 0.30916259 | 8 | 29 |

This remains a small representative stress matrix, not a broad parameter scan.

## 6. Long-Run Diagnostics Summary

Formal long-run diagnostics:

```text
diagnostic_step_count = 13
monotone_time = 1
all_finite = 1
pressure_diagnostic_only = true
min_q_margin = 0.3076700830154168
max_div_after_projection = 3.800380353740062e-07
max_newton_iterations = 2
max_gmres_iterations = 9
max_closure_iter = 8
max_closure_grad_norm = 8.971945933589268e-07
```

The exported diagnostics CSV contains 13 state rows plus header:

```text
reports/long_run/long_run_diagnostics.csv
```

Progress logging used the configured stride and recorded 3 progress entries for the formal long-run.

## 7. Long-Run Exports

Generated:

```text
reports/long_run/long_run_summary.csv
reports/long_run/long_run_summary.md
reports/long_run/long_run_diagnostics.csv
reports/long_run/stress_matrix_summary.csv
reports/long_run/stress_matrix_summary.md
```

Export policy:

- pressure is marked diagnostic-only;
- incomplete runs include their reason;
- no heavy closure blocks are exported;
- no dense JVP matrices are exported;
- no Krylov vectors are exported.

## 8. Progress / Runtime-Cap Behavior

`BE2_periodic_progress_logger` records:

```text
step
time
runtime_elapsed
q_margin_min
div_after_projection
newton_iterations
gmres_iterations
closure_max_iter
closure_max_grad_norm
residual_reduction_ratio
```

The logger is passive:

```text
changes_solver_state = false
pressure_diagnostic_only = true
```

Runtime caps are checked between completed workflow stages/steps. When the cap is reached, the helper returns:

```text
reason = runtime_cap_reached
conclusion = runtime_cap_reached
```

and the report must treat the run as incomplete rather than as a closure/Newton/projection mathematical failure.

## 9. Pressure Diagnostic-Only Confirmation

Pressure remains diagnostic-only:

- long-run and stress-matrix summaries mark `pressure_diagnostic_only = true`;
- exported Markdown states pressure is diagnostic-only;
- pressure is not included in primary q/v combined pass/fail;
- pressure does not control stress-matrix pass/fail.

## 10. No-Formula-Change Audit

`test_BE2_round41_no_formula_change` passed:

```text
checked_new_file_count = 15
checked_source_file_count = 7
residual_mutation_inf = 0
jvp_mutation_inf = 0
startup_jvp_relative_error = 2.669846050712986e-11
round40_production_validated = 0
bfgs_same = 1
linesearch_same = 1
quasi_entropy4_same = 1
production_validated = 0
forbidden_path_touched = 0
```

Static forbidden-pattern scan over the new Round 41 helper/doc/example set found no production finite-difference JVP, residual-differencing matvec, `be_legendre`, `../matlab`, or fully-production-validated wording violation.

`checkcode` result for the 7 new helpers and 6 new tests:

```text
CHECKCODE_TOTAL = 0
```

## 11. Forbidden Files / Paths Status

Not touched:

- Round 04/05/06 second-order residual formula path;
- Round 10/11 analytic JVP formula path;
- full-parameter startup residual/JVP formula path;
- closure BFGS + LineSearch math path;
- `../matlab`;
- Dirichlet/LGL second-order path.

Not added:

- finite-difference production JVP;
- residual-differencing production matvec;
- pressure-in-primary-q/v acceptance;
- fully-production-validated claim.

## 12. Test Results

Target Round 41 tests:

```text
test_BE2_periodic_progress_logger: PASS
test_BE2_run_periodic_capped_long_smoke: PASS
test_BE2_periodic_stress_matrix_validation: PASS
test_BE2_periodic_long_run_diagnostics_summary: PASS
test_BE2_export_periodic_long_run_summary: PASS
test_BE2_round41_no_formula_change: PASS
```

Full suite:

```text
Running 232 BE2 tests...
All BE2 tests passed.
TEST_COUNT = 232
FAILURE_COUNT = 0
```

## 13. Uncertainties

- The long-run remains capped and bounded (`Nx = Ny = 8`, 12 steps), so this is not a true long-time production validation.
- Manual `n=32` was not executed by default; the formal status is `not_run_manual_only`.
- Stress matrix coverage is representative and bounded; it is not a broad parameter scan.
- True large-grid, broad-parameter, and Dirichlet/LGL validation remain outside this round.

## 14. Next-Round Suggestions

1. Run the capped manual `n=32` periodic smoke explicitly and record completed/capped status.
2. Extend bounded long-run duration under a larger runtime cap while keeping the same diagnostics/export path.
3. Add a slightly larger representative stress matrix only after confirming runtime remains controlled.
4. Keep pressure diagnostic-only unless a separate pressure-focused validation standard is explicitly introduced.
