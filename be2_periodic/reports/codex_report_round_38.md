# Codex Report Round 38

## 1. Summary

Round 38 advances the Round 37 production-candidate periodic solver workflow to a bounded, reproducible workflow with:

- bounded n=4/n=8 smoke suite;
- diagnostics threshold policy;
- CSV/Markdown history and run-info export;
- lightweight MAT load support;
- explicit restart behavior;
- production-candidate maturity map;
- bounded run summary report.

This is a bounded production-candidate periodic BE2 solver workflow. It is not a fully production-validated solver.

## 2. Modified Files

- `src/solver/BE2_make_periodic_solver_options.m`
  - added non-formula options for restart history, export directory, history basename, diagnostic thresholds, and warning thresholds.
- `src/solver/BE2_run_periodic_case.m`
  - added optional `save_restart_history` handling so saved lightweight states can include `q_prev` and `v_prev`.
  - fixed saved-state struct preallocation for restart-capable lightweight output.
- `src/solver/BE2_save_periodic_run_lightweight.m`
  - added public option fields for restart/export metadata.

No residual/JVP/startup/closure formula file was modified.

## 3. New Files

Documentation:

- `docs/BOUNDED_PERIODIC_SOLVER_VALIDATION_SPEC.md`
- `docs/PERIODIC_SOLVER_RESTART_POLICY.md`
- `docs/PERIODIC_SOLVER_HISTORY_EXPORT_POLICY.md`
- `docs/PRODUCTION_CANDIDATE_MATURITY_MAP.md`
- `docs/PERIODIC_SOLVER_DIAGNOSTIC_THRESHOLDS.md`

Solver/export/restart helpers:

- `src/solver/BE2_export_periodic_run_history.m`
- `src/solver/BE2_load_periodic_run_lightweight.m`
- `src/solver/BE2_restart_periodic_case_from_lightweight.m`
- `src/solver/BE2_check_periodic_solver_diagnostic_thresholds.m`
- `src/solver/BE2_run_periodic_bounded_smoke_suite.m`
- `src/solver/BE2_periodic_solver_maturity_summary.m`

Examples:

- `examples/run_BE2_periodic_bounded_n8_case.m`
- `examples/run_BE2_periodic_restart_smoke.m`
- `examples/run_BE2_periodic_export_diagnostics.m`

Tests:

- `tests/test_BE2_export_periodic_run_history.m`
- `tests/test_BE2_load_periodic_run_lightweight.m`
- `tests/test_BE2_restart_periodic_case_from_lightweight.m`
- `tests/test_BE2_check_periodic_solver_diagnostic_thresholds.m`
- `tests/test_BE2_run_periodic_bounded_smoke_suite.m`
- `tests/test_BE2_periodic_solver_maturity_summary.m`
- `tests/test_BE2_round38_no_formula_change.m`

Generated reports/exports:

- `reports/periodic_solver_bounded_smoke_round38.md`
- `reports/periodic_solver_maturity_round38.md`
- `reports/periodic_solver_history.csv`
- `reports/periodic_solver_history.md`
- `reports/periodic_solver_run_info.md`
- `reports/codex_report_round_38.md`

## 4. Bounded n=4/n=8 Smoke Suite

New entry:

```matlab
suite = BE2_run_periodic_bounded_smoke_suite(opts)
```

Default cases:

```text
case_A: Nx = Ny = 4, num_steps = 4, case_01_near_isotropic_smooth
case_B: Nx = Ny = 8, num_steps = 4, case_03_mixed_qv_smooth
case_C: Nx = Ny = 8, num_steps = 4, case_02_velocity_vortex_smooth
```

Observed bounded suite result:

```text
case_count = 3
grid_values = [4 8]
max_div_after_projection = 3.800380353740062e-07
min_q_margin = 0.3086360899243961
max_closure_iter = 9
max_closure_grad_norm = 8.807957050785592e-07
closure_failure_count = 0
newton_failure_count = 0
conclusion = bounded_periodic_smoke_passed
```

Generated summary:

```text
reports/periodic_solver_bounded_smoke_round38.md
```

## 5. Diagnostic Threshold Results

New entry:

```matlab
check = BE2_check_periodic_solver_diagnostic_thresholds(result, run_info, opts)
```

Default pass/fail thresholds:

```text
solver_success == true
max_div_after_projection <= 1e-6
min_q_margin >= 1e-6
closure_failure_count == 0
newton_failure_count == 0
final state finite
```

Default warning thresholds:

```text
max_closure_grad_norm > 1e-5
max_closure_iter > 80
max_residual_reduction_ratio > 1e-6
abs(pressure_mean) > 1e-10
```

Tested behavior:

```text
normal_pass = 1
high_div_pass = 0
closure_bad_pass = 0
pressure_warning_count = 1
pressure_diagnostic_only = 1
```

Pressure mean is only a gauge diagnostic and does not fail the primary q/v threshold check.

## 6. History And Run-Info Export

New entry:

```matlab
exports = BE2_export_periodic_run_history(result, run_info, opts)
```

Generated files:

```text
reports/periodic_solver_history.csv
reports/periodic_solver_history.md
reports/periodic_solver_run_info.md
```

The exported history includes:

```text
step
time
newton_iterations
gmres_iterations
initial_residual_norm
final_residual_norm
residual_reduction_ratio
q_margin_min
qbar_projection_count
div_after_projection
pressure_mean
closure_max_iter
closure_max_grad_norm
closure_reset_count
closure_failure_count
closure_line_search_failure_count
runtime
```

The export explicitly marks pressure as diagnostic-only. It does not export closure heavy blocks, dense JVP artifacts, or Krylov vectors.

## 7. Lightweight Load Test

New entry:

```matlab
loaded = BE2_load_periodic_run_lightweight(path)
```

Observed test result:

```text
saved_state_count = 4
history_length = 4
has_restart_history = 1
has_heavy_closure_blocks = 0
loaded final state matches original final state
```

Loaded content includes:

```text
saved_states_light
history
summary
options
params_summary
final_state
```

## 8. Restart Test

New entry:

```matlab
[result2, run_info2] = BE2_restart_periodic_case_from_lightweight(path, restart_opts)
```

Restart policy:

- without `save_restart_history`, restart fails clearly with `insufficient_history_for_second_order_restart`;
- with `save_restart_history = true`, saved states include `q_prev` and `v_prev`, enabling second-order restart.

Observed test result:

```text
weak_reason = insufficient_history_for_second_order_restart
restart_success = 1
final_step = 5
q_margin_min = 0.3092486139466598
div_after_projection = 5.388969208893404e-09
```

## 9. Maturity Summary

New entry:

```matlab
maturity = BE2_periodic_solver_maturity_summary(opts)
```

Generated report:

```text
reports/periodic_solver_maturity_round38.md
```

Maturity status:

```text
component_residual = verified
component_jvp = verified
component_startup = L2_verified
component_closure = MATLAB_BFGS_LineSearch_locked
component_pressure_projection = verified
component_l2_manufactured = verified
component_periodic_runner = production_candidate
component_restart = bounded_smoke
component_long_time = not_validated
component_large_grid = not_validated
component_dirichlet = not_implemented
production_validated = false
pressure_diagnostic_only = true
```

## 10. Bounded Examples

New examples:

- `examples/run_BE2_periodic_bounded_n8_case.m`
- `examples/run_BE2_periodic_restart_smoke.m`
- `examples/run_BE2_periodic_export_diagnostics.m`

Each file header states that the example is bounded production-candidate smoke, not a fully production-validated simulation.

## 11. Pressure Diagnostic-Only Confirmation

Round 38 preserves the existing pressure policy:

- pressure mean is exported and can trigger a warning;
- pressure accuracy is not part of primary pass/fail;
- pressure is not added to primary q/v combined norms.

This policy is checked by `test_BE2_check_periodic_solver_diagnostic_thresholds` and by existing pressure/L2 tests.

## 12. No-Formula-Change Audit

Round 38 audit result:

```text
checked_new_file_count = 14
residual_mutation_inf = 0
jvp_mutation_inf = 0
startup_jvp_relative_error = 2.669846050712986e-11
round37_production_validated = 0
bfgs_same = 1
linesearch_same = 1
quasi_entropy4_same = 1
production_validated = 0
```

The new files are export/restart/maturity/bounded-smoke helpers. No finite-difference production matvec, Dirichlet/LGL path, or `../matlab` edit was introduced.

## 13. Forbidden Files And Paths

Not modified:

```text
Round 04/05/06 second-order residual formulas
Round 10/11 analytic JVP formulas
full-parameter startup residual/JVP formulas
closure BFGS + LineSearch math path
../matlab reference project
Dirichlet/LGL paths
L2 fixtures/reports
```

Full-suite guardrails report:

```text
forbidden_matvec_hit_count = 0
dirichlet_second_order_file_count = 0
legendre_derivative_hit_count = 0
legacy_recent_file_count = 0
```

## 14. Tests

Targeted Round 38 tests:

```text
test_BE2_export_periodic_run_history
test_BE2_load_periodic_run_lightweight
test_BE2_restart_periodic_case_from_lightweight
test_BE2_check_periodic_solver_diagnostic_thresholds
test_BE2_run_periodic_bounded_smoke_suite
test_BE2_periodic_solver_maturity_summary
test_BE2_round38_no_formula_change
```

All targeted tests passed.

Full suite command:

```matlab
cd('/Users/haixin/Desktop/project_root/be2_periodic')
startup_be2
results = run_all_tests_be2();
fprintf('TEST_COUNT=%d\n', numel(fieldnames(results)));
```

Final full suite result after the last source change:

```text
Running 214 BE2 tests...
All BE2 tests passed.
TEST_COUNT=214
```

## 15. Uncertainties

- The n=8 cases are bounded smoke tests, not large-grid validation.
- Restart is validated for lightweight outputs with `save_restart_history = true`; older Round 37 lightweight files without `q_prev/v_prev` correctly fail restart.
- Long-time behavior remains not validated.
- Dirichlet/LGL second-order support remains not implemented.

## 16. Suggested Next Round

- Add a restart equivalence test comparing one uninterrupted bounded run against split run + restart.
- Add optional per-case export for the bounded smoke suite.
- Add a controlled n=16 bounded smoke only if runtime remains acceptable.
- Decide whether to update the older project status helper to expose `production_candidate_periodic_solver` as a distinct maturity status without implying full production validation.
