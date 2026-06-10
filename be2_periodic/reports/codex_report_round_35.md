# Codex Report Round 35

## 1. Modified Files

No existing second-order residual/JVP formula file, startup residual/JVP formula
file, fixture, production runner, legacy MATLAB path, or Dirichlet/LGL path was
modified for this round.

Round 35 is an additive reporting/export workflow on top of the Round 34
L2-only full BE2 verification protocol.

## 2. New Files

Documentation:

- `docs/L2_VERIFICATION_REPORTING_WORKFLOW.md`
- `docs/PAPER_READY_L2_TABLES_SPEC.md`
- `docs/L2_VERIFICATION_REPRODUCIBILITY_GUIDE.md`
- `docs/PRESSURE_DIAGNOSTIC_TABLE_POLICY.md`

Reporting/export helpers:

- `src/experiments/BE2_export_l2_verification_tables.m`
- `src/experiments/BE2_make_l2_verification_markdown_report.m`
- `src/experiments/BE2_make_l2_verification_latex_tables.m`
- `src/experiments/BE2_make_l2_verification_plot_data.m`
- `src/experiments/BE2_l2_verification_reproducibility_bundle.m`

Example:

- `examples/run_BE2_L2_verification_export_workflow.m`

Tests:

- `tests/test_BE2_export_l2_verification_tables.m`
- `tests/test_BE2_make_l2_verification_markdown_report.m`
- `tests/test_BE2_make_l2_verification_latex_tables.m`
- `tests/test_BE2_make_l2_verification_plot_data.m`
- `tests/test_BE2_l2_verification_reproducibility_bundle.m`
- `tests/test_BE2_round35_no_production_runner.m`

Generated reports/artifacts:

- `reports/l2_verification_summary_round35.md`
- `reports/l2_verification_reproducibility_round35.md`
- `reports/l2_verification_primary_errors_table.csv`
- `reports/l2_verification_primary_errors_table.md`
- `reports/l2_verification_primary_orders_table.csv`
- `reports/l2_verification_primary_orders_table.md`
- `reports/l2_verification_primary_orders_table.tex`
- `reports/l2_verification_acceptance_table.csv`
- `reports/l2_verification_acceptance_table.md`
- `reports/l2_verification_acceptance_table.tex`
- `reports/l2_verification_pressure_diagnostics_table.csv`
- `reports/l2_verification_pressure_diagnostics_table.md`
- `reports/l2_verification_pressure_diagnostics_table.tex`
- `reports/l2_verification_solver_diagnostics_table.csv`
- `reports/l2_verification_solver_diagnostics_table.md`
- `reports/l2_verification_plot_data.csv`
- `reports/l2_verification_plot_data.mat`
- `reports/codex_report_round_35.md`

## 3. Exported CSV/Markdown/LaTeX Tables

Main helper:

```matlab
exports = BE2_export_l2_verification_tables(report, opts)
```

The export helper writes primary L2 error/order tables, primary acceptance
tables, pressure diagnostic-only tables, and solver/projection diagnostic
tables under `reports/`.

CSV and Markdown:

- `l2_verification_primary_errors_table.csv`
- `l2_verification_primary_errors_table.md`
- `l2_verification_primary_orders_table.csv`
- `l2_verification_primary_orders_table.md`
- `l2_verification_acceptance_table.csv`
- `l2_verification_acceptance_table.md`
- `l2_verification_pressure_diagnostics_table.csv`
- `l2_verification_pressure_diagnostics_table.md`
- `l2_verification_solver_diagnostics_table.csv`
- `l2_verification_solver_diagnostics_table.md`

LaTeX:

- `l2_verification_primary_orders_table.tex`
- `l2_verification_acceptance_table.tex`
- `l2_verification_pressure_diagnostics_table.tex`

The primary LaTeX and acceptance tables contain only primary L2 quantities and
acceptance fields.  The pressure LaTeX table is separate and explicitly
diagnostic-only.

## 4. Primary L2 Verification Summary

The primary metrics remain:

```text
q_l2
v_l2
vtilde_l2
combined_qv_l2 = sqrt(q_l2^2 + v_l2^2)
```

Pressure is excluded from `combined_qv_l2` and is not used for pass/fail.

Default Round 35 export run:

```text
Nx = Ny = 4
T = 2e-3
ntime_list = [2, 4, 8]
dt_list = [1e-3, 5e-4, 2.5e-4]
case family = 3 manufactured cases
```

Primary mixed case:

```text
case_name = case_03_mixed_qv_coupled
q_l2_orders           = [2.000430323, 2.001111464]
v_l2_orders           = [2.000405386, 2.000203028]
vtilde_l2_orders      = [2.000407420, 2.000203532]
combined_qv_l2_orders = [2.000405394, 2.000203305]
```

Round 35 conclusion:

```text
In the controlled full BE2 continuous-forced manufactured verification, the
complete scheme with full-parameter first-order startup demonstrates
second-order temporal accuracy in the L2 norm for q, projected velocity v, and
combined q/v metrics. Pressure is reported as a diagnostic variable and is not
used in the primary L2 accuracy conclusion.
```

## 5. Case-Family Acceptance Table

The exported acceptance table is:

```text
case_name                                primary_L2_pass  q_L2_pass  v_L2_pass  combined_qv_L2_pass  last_valid_order_q  last_valid_order_v  last_valid_order_combined_qv
case_01_small_amplitude_q_dominated      1                1          1          1                    2.002041728         2.000205826         2.000258560
case_02_velocity_dominated               1                1          1          1                    1.999761354         2.000203283         2.000203269
case_03_mixed_qv_coupled                 1                1          1          1                    2.001111464         2.000203028         2.000203305
```

All three case-family complete-scheme primary L2 checks pass.

## 6. Primary Error/Order Tables

Primary error table columns:

```text
case_name, Nx, Ny, T, ntime, dt, q_l2, v_l2, vtilde_l2, combined_qv_l2
```

Primary order table columns:

```text
case_name, Nx, Ny, T, dt_pair, q_l2_order, v_l2_order,
vtilde_l2_order, combined_qv_l2_order
```

Exported order rows:

```text
case_01_small_amplitude_q_dominated, 1e-3_to_5e-4:
  q = 2.000075504, v = 2.000405752, vtilde = 2.000409183, combined = 2.000396256
case_01_small_amplitude_q_dominated, 5e-4_to_2.5e-4:
  q = 2.002041728, v = 2.000205826, vtilde = 2.000205715, combined = 2.000258560

case_02_velocity_dominated, 1e-3_to_5e-4:
  q = 1.999788335, v = 2.000405456, vtilde = 2.000407761, combined = 2.000405437
case_02_velocity_dominated, 5e-4_to_2.5e-4:
  q = 1.999761354, v = 2.000203283, vtilde = 2.000203859, combined = 2.000203269

case_03_mixed_qv_coupled, 1e-3_to_5e-4:
  q = 2.000430323, v = 2.000405386, vtilde = 2.000407420, combined = 2.000405394
case_03_mixed_qv_coupled, 5e-4_to_2.5e-4:
  q = 2.001111464, v = 2.000203028, vtilde = 2.000203532, combined = 2.000203305
```

## 7. Pressure Diagnostic-Only Table

Pressure diagnostics are exported separately:

```text
case_name, dt, p_zero_mean_l2, gradp_l2, p_zero_mean_order, gradp_order, diagnostic_only
```

Exported rows:

```text
case_01_small_amplitude_q_dominated:
  dt = 1e-3:   p = 3.507666613e-07, gradp = 3.507666610e-07, order = NaN, diagnostic_only = 1
  dt = 5e-4:   p = 1.743498627e-07, gradp = 1.743498622e-07, order = 1.008526405 / 1.008526407
  dt = 2.5e-4: p = 8.691556485e-08, gradp = 8.691556404e-08, order = 1.004298765 / 1.004298774

case_02_velocity_dominated:
  dt = 1e-3:   p = 1.030368776e-07, gradp = 1.030368733e-07, order = NaN, diagnostic_only = 1
  dt = 5e-4:   p = 3.965210641e-08, gradp = 3.965209645e-08, order = 1.377691367 / 1.377691670
  dt = 2.5e-4: p = 1.800585168e-08, gradp = 1.800583000e-08, order = 1.138931667 / 1.138933041

case_03_mixed_qv_coupled:
  dt = 1e-3:   p = 1.974125999e-07, gradp = 1.974125986e-07, order = NaN, diagnostic_only = 1
  dt = 5e-4:   p = 9.433292512e-08, gradp = 9.433292253e-08, order = 1.065380763 / 1.065380794
  dt = 2.5e-4: p = 4.651917613e-08, gradp = 4.651917116e-08, order = 1.019935858 / 1.019935972
```

No pressure pass/fail field is present in the primary or acceptance tables.

## 8. Solver/Q-Margin/Divergence Diagnostics

Exported solver/projection diagnostics:

```text
case_name                                max_div_after_projection  min_q_distance_to_lower  max_qbar_projection_count  max_forcing_projection_count  solver_success_all  max_residual_reduction_ratio
case_01_small_amplitude_q_dominated      6.932138952e-14           0.3320000061             0                           0                             1                   1.267879306e-10
case_02_velocity_dominated               6.591036142e-14           0.3330000010             0                           0                             1                   3.407998156e-10
case_03_mixed_qv_coupled                 5.670038976e-14           0.3326666701             0                           0                             1                   3.233200860e-10
```

These diagnostics support the controlled verification run but are not separate
production-readiness claims.

## 9. Plot Data Files

Helper:

```matlab
plot_data = BE2_make_l2_verification_plot_data(report, exports, opts)
```

Generated files:

- `reports/l2_verification_plot_data.csv`
- `reports/l2_verification_plot_data.mat`

CSV columns:

```text
case_name, dt, q_l2, v_l2, vtilde_l2, combined_qv_l2, reference_slope_dt2
```

The plot data contains only the primary L2 metrics plus the optional `dt^2`
reference slope.  Pressure is not included in this primary plot data file.

## 10. Reproducibility Bundle

Helper:

```matlab
bundle = BE2_l2_verification_reproducibility_bundle(opts)
```

Generated file:

- `reports/l2_verification_reproducibility_round35.md`

Default reproducibility command:

```matlab
cd('/Users/haixin/Desktop/project_root/be2_periodic')
startup_be2
opts = struct('l2_verification_Nx', 4, 'l2_verification_Ny', 4, ...
    'l2_verification_T', 2.0e-3, 'l2_ntime_list', [2, 4, 8]);
report = BE2_complete_scheme_full_parameter_startup_L2_experiment(opts);
summary = BE2_l2_verification_report_summary(report);
exports = BE2_export_l2_verification_tables(report, opts);
md = BE2_make_l2_verification_markdown_report(report, exports, opts);
tex = BE2_make_l2_verification_latex_tables(report, exports, opts);
plot_data = BE2_make_l2_verification_plot_data(report, exports, opts);
```

The bundle is explicitly a reporting/export workflow and not a production
runner.

## 11. Manual n=31 Instructions

The manual higher-resolution script is still available:

```matlab
run('/Users/haixin/Desktop/project_root/be2_periodic/examples/run_BE2_L2_verification_n31.m')
```

Equivalent command from a MATLAB session whose current folder is
`/Users/haixin/Desktop/project_root`:

```matlab
run('be2_periodic/examples/run_BE2_L2_verification_n31.m')
```

`n=31` is a manual verification experiment and is not part of the default test
suite.

## 12. No-Production/No-FD/No-Legacy Audit

New guardrail:

```matlab
test_BE2_round35_no_production_runner
```

The audit checks that Round 35:

- does not add a production trajectory runner;
- does not add a production stepper;
- does not add a production Newton-GMRES solver;
- does not add a finite-difference JVP or residual-differencing matvec;
- does not enter Dirichlet/LGL derivative paths;
- does not modify recent `../matlab` legacy files;
- keeps the new files marked with reporting/export/verification semantics;
- does not claim production-grade validation completion.

The full test run passed this audit.

## 13. Forbidden Files Status

Forbidden areas were not modified in Round 35:

```text
Round 04/05/06 second-order residual formulas: unchanged
Round 10/11 analytic second-order JVP formulas: unchanged
startup residual/JVP formulas: unchanged
existing fixtures: unchanged
../matlab first-order code: unchanged
Dirichlet/LGL second-order paths: unchanged
production runner/stepper/solver paths: not added
finite-difference JVP/residual-differencing matvec: not added
pressure in primary combined norm: not added
pressure pass/fail: not added
```

## 14. Tests

Full command used:

```matlab
cd('/Users/haixin/Desktop/project_root/be2_periodic')
startup_be2
results = run_all_tests_be2();
fprintf('TEST_COUNT=%d\n', numel(fieldnames(results)));
```

Result:

```text
Running 194 BE2 tests...
All BE2 tests passed.
TEST_COUNT=194
```

Round 35 tests included in the full pass:

```text
test_BE2_export_l2_verification_tables
test_BE2_make_l2_verification_latex_tables
test_BE2_make_l2_verification_markdown_report
test_BE2_make_l2_verification_plot_data
test_BE2_l2_verification_reproducibility_bundle
test_BE2_round35_no_production_runner
```

## 15. Uncertain Issues

No unresolved implementation issue remains for the Round 35 reporting/export
scope.

Remaining limitations are intentional:

- the workflow reports controlled periodic manufactured L2 verification, not
  production-grade validation;
- pressure is diagnostic-only and is not required to be second order;
- the default automated test path uses a small-grid report;
- the `n=31` script remains manual and was not added to the default test suite.

## 16. Next-Round Suggestion

A natural Round 36 task would be to consume the exported plot data and generate
paper/meeting-ready figures, or to run and archive the manual `n=31`
verification output if higher-resolution evidence is needed for presentation.
