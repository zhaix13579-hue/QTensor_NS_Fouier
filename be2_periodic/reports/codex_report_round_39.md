# Codex Report Round 39

Date: 2026-06-08

Round 39 goal: validate the practical usability of the production-candidate periodic BE2 solver workflow through restart equivalence, bounded `n=16` smoke, per-case bounded exports, unified status exposure, and runtime/Newton/closure summaries.

This remains a bounded production-candidate periodic solver workflow. It is not a fully production-validated solver.

## 1. Modified Files

- `src/solver/BE2_run_periodic_bounded_smoke_suite.m`
  - Added per-case `runtime_total`.
  - Added per-case and suite-level Newton/GMRES summary fields.
  - Kept the existing bounded suite cases and numerical workflow unchanged.

## 2. New Files

Docs:

- `docs/RESTART_EQUIVALENCE_PROTOCOL.md`
- `docs/BOUNDED_N16_PERIODIC_SMOKE_SPEC.md`
- `docs/PER_CASE_BOUNDED_EXPORT_POLICY.md`
- `docs/PRODUCTION_CANDIDATE_STATUS_POLICY.md`
- `docs/PERIODIC_SOLVER_RUNTIME_SUMMARY_SPEC.md`

Solver/export helpers:

- `src/solver/BE2_periodic_restart_equivalence_test.m`
- `src/solver/BE2_run_periodic_bounded_n16_case.m`
- `src/solver/BE2_export_bounded_smoke_suite_per_case.m`
- `src/solver/BE2_periodic_solver_status_summary.m`
- `src/solver/BE2_periodic_runtime_profile_summary.m`

Examples:

- `examples/run_BE2_periodic_restart_equivalence.m`
- `examples/run_BE2_periodic_bounded_n16_case.m`
- `examples/run_BE2_periodic_status_summary.m`

Tests:

- `tests/test_BE2_periodic_restart_equivalence.m`
- `tests/test_BE2_run_periodic_bounded_n16_case_smoke.m`
- `tests/test_BE2_export_bounded_smoke_suite_per_case.m`
- `tests/test_BE2_periodic_solver_status_summary.m`
- `tests/test_BE2_periodic_runtime_profile_summary.m`
- `tests/test_BE2_round39_no_formula_change.m`

Generated artifacts:

- `reports/periodic_solver_status_round39.md`
- `reports/bounded_smoke/case_A_history.csv`
- `reports/bounded_smoke/case_A_run_info.md`
- `reports/bounded_smoke/case_B_history.csv`
- `reports/bounded_smoke/case_B_run_info.md`
- `reports/bounded_smoke/case_C_history.csv`
- `reports/bounded_smoke/case_C_run_info.md`
- `reports/bounded_smoke/bounded_smoke_summary.csv`
- `reports/bounded_smoke/bounded_smoke_summary.md`
- `reports/periodic_solver_runs/round39_restart_seed.mat`
- `reports/periodic_solver_runs/round39_n16_smoke.mat`
- `reports/round39_workflow_results.mat`

## 3. Restart Equivalence Result

Command path:

```matlab
eq = BE2_periodic_restart_equivalence_test(struct( ...
    'Nx', 4, 'Ny', 4, ...
    'num_steps_total', 6, 'split_step', 3, ...
    'tolerance', 1e-10));
```

Result:

```text
success = 1
reason = restart_equivalence_passed
q_l2 = 0
v_l2 = 0
combined_qv_l2 = 0
p_zero_mean_l2 = 0
final_step_full = 6
final_step_restart = 6
tolerance = 1e-10
```

Primary pass/fail uses only `q_l2`, `v_l2`, and `combined_qv_l2`. Pressure is reported as zero-mean diagnostic only.

## 4. Bounded N16 Smoke Result

Command path:

```matlab
case16 = BE2_run_periodic_bounded_n16_case(struct( ...
    'Nx', 16, 'Ny', 16, ...
    'num_steps', 4, ...
    'save_lightweight', true));
```

Result:

```text
success = 1
conclusion = bounded_n16_smoke_passed
num_steps_completed = 4
max_div_after_projection = 5.864060034300409e-11
min_q_margin = 0.3085594430678643
max_closure_iter = 8
max_closure_grad_norm = 8.882930753523519e-07
closure_failure_count = 0
newton_failure_count = 0
runtime_total = 13.97346041666667
```

This is a bounded short smoke case, not a large-grid or long-time validation.

## 5. Per-Case Bounded Export

Export directory:

```text
reports/bounded_smoke
```

Generated files:

```text
case_A_history.csv
case_A_run_info.md
case_B_history.csv
case_B_run_info.md
case_C_history.csv
case_C_run_info.md
bounded_smoke_summary.csv
bounded_smoke_summary.md
```

Summary:

| case_name | Nx | Ny | steps | success | threshold_pass | max_div_after_projection | min_q_margin | max_closure_iter | max_closure_grad_norm | runtime_total |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| case_A_n4_near_isotropic | 4 | 4 | 4 | 1 | 1 | 3.481583161935399e-08 | 0.3222998949747302 | 9 | 8.256979360986419e-07 | 1.301594458333333 |
| case_B_n8_mixed | 8 | 8 | 4 | 1 | 1 | 3.800380353740062e-07 | 0.3086360899243961 | 8 | 8.807957050785592e-07 | 3.82163875 |
| case_C_n8_velocity_vortex | 8 | 8 | 4 | 1 | 1 | 2.993124542373627e-07 | 0.3165932607622101 | 9 | 8.486254344176234e-07 | 4.273697041666667 |

The export helper writes compact history and run-info files only. Heavy closure blocks are not exported.

## 6. Status Summary

Generated:

```text
reports/periodic_solver_status_round39.md
```

Status:

```text
periodic_solver_status = production_candidate_periodic_solver
production_validated = false
pressure_diagnostic_only = true
bounded_smoke.n4 = passed
bounded_smoke.n8 = passed
bounded_smoke.n16 = passed
n16_conclusion = bounded_n16_smoke_passed
```

Verified sections in the status report:

```text
residual
analytic_jvp
full_parameter_startup
L2_manufactured_verification
closure_BFGS_LineSearch
pressure_projection
bounded_n4_n8_smoke
restart_load
```

Not yet validated:

```text
long_time
large_grid
broad_parameter_scan
Dirichlet_LGL
```

## 7. Runtime Profile Summary

Input: actual bounded suite with three cases.

```text
total_runtime = 9.043575291666667
runtime_per_step = 0.7536312743055555
max_runtime_step = 1.03534021875
mean_newton_iterations = 1.666666666666667
max_newton_iterations = 2
mean_gmres_iterations = 6.916666666666667
max_gmres_iterations = 10
mean_closure_iter = 8.666666666666666
max_closure_iter = 9
max_closure_grad_norm = 8.807957050785592e-07
closure_failure_count = 0
newton_failure_count = 0
```

This is diagnostic and intended for later performance triage. It does not change algorithm behavior.

## 8. Pressure Diagnostic-Only Confirmation

Round 39 keeps pressure out of primary q/v pass/fail:

- Restart equivalence primary norm: `q_l2`, `v_l2`, `combined_qv_l2`.
- Pressure restart field: `p_zero_mean_l2`, diagnostic only.
- Per-case export files state: `Pressure is diagnostic-only.`
- Status report states: `Pressure is diagnostic-only.`

## 9. No-Formula-Change Audit

`test_BE2_round39_no_formula_change` passed:

```text
checked_new_file_count = 13
checked_source_file_count = 5
residual_mutation_inf = 0
jvp_mutation_inf = 0
startup_jvp_relative_error = 2.669846050712986e-11
round38_production_validated = 0
bfgs_same = 1
linesearch_same = 1
quasi_entropy4_same = 1
production_validated = 0
forbidden_path_touched = 0
```

Additional source scan over `src/solver` found no forbidden numerical-differencing patterns in production solver files.

## 10. Forbidden Files And Paths

Not modified:

- Round 04/05/06 second-order residual formulas.
- Round 10/11 analytic JVP formulas.
- Full-parameter startup residual/JVP formulas.
- Closure BFGS + LineSearch math path.
- `../matlab`.
- Dirichlet/LGL solver paths.
- L2 fixtures/reports.

No finite-differencing production matvec or residual-differencing matvec was added.

## 11. Test Results

Targeted Round 39 tests:

```text
test_BE2_periodic_restart_equivalence: PASS
test_BE2_run_periodic_bounded_n16_case_smoke: PASS
test_BE2_export_bounded_smoke_suite_per_case: PASS
test_BE2_periodic_solver_status_summary: PASS
test_BE2_periodic_runtime_profile_summary: PASS
test_BE2_round39_no_formula_change: PASS
```

Full suite:

```text
Running 220 BE2 tests...
All BE2 tests passed.
TEST_COUNT = 220
```

`checkcode` on the five new solver helpers and six new tests returned zero messages.

## 12. Uncertainties

- `n=16` was validated only as a short bounded smoke case.
- Long-time restart chains are still not validated.
- Large grids beyond bounded smoke are still not validated.
- Broad parameter scans are still not validated.
- Dirichlet/LGL remains outside this periodic workflow.
- Runtime numbers are local measured diagnostics and should not be treated as benchmark-stable.

## 13. Next-Round Suggestions

1. Add a longer but still bounded restart chain, for example multiple save/load cycles with fixed `n=8`.
2. Add optional manual `n=32` smoke with an explicit runtime cap and no default full-suite execution.
3. Add a compact parameter sweep over selected closure/Newton stress cases.
4. Add a status-summary reader that can ingest saved result MAT files and regenerate the same maturity report without rerunning.

Final Round 39 status:

```text
periodic BE2 solver is a bounded, restart-capable, diagnostics-exportable
production-candidate workflow.
```

It is not a fully production-validated solver.
