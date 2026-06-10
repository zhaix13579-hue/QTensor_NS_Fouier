# Codex Report Round 40

Date: 2026-06-08

Round 40 goal: bounded robustness validation for the production-candidate periodic BE2 solver workflow. This round added repeated restart-chain validation, compact parameter sweep, closure/Newton stress smoke cases, saved-artifact status regeneration, a manual `n=32` helper, and a robustness summary report.

This remains a production-candidate workflow. It is not a fully production-validated solver.

## 1. Modified Files

- `src/solver/BE2_make_periodic_solver_options.m`
  - Preserves optional physical parameters (`rho_s`, `eta`, `c`, `zeta`, `I22`, `m0`, `c02`, `c21`, `c22`, `c24`) for bounded parameter-sweep runs.
- `src/solver/BE2_run_periodic_case.m`
  - Uses `BE2_periodic_params_from_options` to pass selected physical parameters to the existing solver path.
- `src/solver/BE2_restart_periodic_case_from_lightweight.m`
  - Uses the same option-to-parameter helper for restarted segments.
- `src/solver/BE2_save_periodic_run_lightweight.m`
  - Saves the public initial-case and physical-parameter options needed for restart/status workflows.
- `src/solver/BE2_make_periodic_initial_state.m`
  - Adds bounded stress initial states only; no residual/JVP/startup/closure formula changed.

## 2. New Files

Docs:

- `docs/BOUNDED_ROBUSTNESS_VALIDATION_SPEC.md`
- `docs/MULTI_RESTART_CHAIN_PROTOCOL.md`
- `docs/COMPACT_PARAMETER_SWEEP_POLICY.md`
- `docs/CLOSURE_NEWTON_STRESS_CASES_SPEC.md`
- `docs/SAVED_RESULT_STATUS_READER_SPEC.md`

Solver / validation helpers:

- `src/solver/BE2_periodic_params_from_options.m`
- `src/solver/BE2_periodic_multi_restart_chain_test.m`
- `src/solver/BE2_periodic_compact_parameter_sweep.m`
- `src/solver/BE2_periodic_closure_newton_stress_suite.m`
- `src/solver/BE2_run_periodic_bounded_n32_manual_case.m`
- `src/solver/BE2_periodic_status_from_saved_results.m`
- `src/solver/BE2_periodic_robustness_report_summary.m`

Examples:

- `examples/run_BE2_periodic_multi_restart_chain.m`
- `examples/run_BE2_periodic_compact_parameter_sweep.m`
- `examples/run_BE2_periodic_closure_newton_stress_suite.m`
- `examples/run_BE2_periodic_bounded_n32_manual_case.m`

Tests:

- `tests/test_BE2_periodic_multi_restart_chain_test.m`
- `tests/test_BE2_periodic_compact_parameter_sweep.m`
- `tests/test_BE2_periodic_closure_newton_stress_suite.m`
- `tests/test_BE2_periodic_status_from_saved_results.m`
- `tests/test_BE2_periodic_robustness_report_summary.m`
- `tests/test_BE2_round40_no_formula_change.m`

Generated artifacts:

- `reports/periodic_solver_robustness_round40.md`
- `reports/periodic_solver_status_from_saved_round40.md`
- `reports/round40_robustness_results.mat`
- `reports/periodic_solver_runs/round40_chain_segment_01.mat`
- `reports/periodic_solver_runs/round40_chain_segment_02.mat`
- `reports/periodic_solver_runs/round40_chain_segment_03.mat`
- `reports/periodic_solver_runs/round40_chain_segment_04.mat`

## 3. Multi-Restart Chain Result

Formal artifact run:

```matlab
chain = BE2_periodic_multi_restart_chain_test(struct( ...
    'Nx', 8, 'Ny', 8, ...
    'total_steps', 8, ...
    'segment_steps', 2, ...
    'tolerance', 1e-9));
```

Result:

```text
success = 1
reason = multi_restart_chain_passed
num_segments = 4
q_l2 = 0
v_l2 = 0
combined_qv_l2 = 0
p_zero_mean_l2 = 0
max_div_after_projection = 3.800380353740062e-07
min_q_margin = 0.30815737111252
closure_failure_count = 0
newton_failure_count = 0
runtime_total = 20.02810045833333
```

Primary restart-chain pass/fail uses only q/v norms. Pressure is zero-mean diagnostic-only.

## 4. Compact Parameter Sweep Result

Formal artifact run:

```matlab
sweep = BE2_periodic_compact_parameter_sweep(struct( ...
    'Nx', 4, 'Ny', 4, ...
    'num_steps', 3));
```

Summary:

```text
conclusion = compact_parameter_sweep_passed
case_count = 7
max_div_after_projection = 3.108805247727527e-07
min_q_margin = 0.309480960729566
max_closure_iter = 8
max_closure_grad_norm = 8.389195913223367e-07
closure_failure_count = 0
newton_failure_count = 0
runtime_total = 6.55739375
```

Per-case results:

| case | parameter | value | success | threshold_pass | max_div_after_projection | min_q_margin | max_closure_iter | max_closure_grad_norm |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| baseline | eta | 1 | 1 | 1 | 1.564198416109481e-07 | 0.3094809798467701 | 8 | 8.385219042753905e-07 |
| eta_half | eta | 0.5 | 1 | 1 | 1.575272606329773e-07 | 0.3094809798793201 | 8 | 8.385234475801209e-07 |
| eta_double | eta | 2 | 1 | 1 | 1.542484977504864e-07 | 0.3094809797818857 | 8 | 8.38518830940819e-07 |
| rho_s_half | rho_s | 0.5 | 1 | 1 | 3.108805247727527e-07 | 0.3094809724953125 | 8 | 8.385217851304515e-07 |
| rho_s_double | rho_s | 2 | 1 | 1 | 7.845684959732179e-08 | 0.3094809835481951 | 8 | 8.385219626399156e-07 |
| c_half | c | 0.5 | 1 | 1 | 9.260853962269507e-08 | 0.309480960729566 | 8 | 8.381242967041061e-07 |
| c_one_point_five | c | 1.5 | 1 | 1 | 2.206422074783796e-07 | 0.3094809975362725 | 8 | 8.389195913223367e-07 |

This is a compact bounded smoke sweep, not a broad parameter validation.

## 5. Closure/Newton Stress Suite Result

Formal artifact run:

```matlab
stress = BE2_periodic_closure_newton_stress_suite(struct( ...
    'Nx', 4, 'Ny', 4, ...
    'num_steps', 2));
```

Summary:

```text
conclusion = bounded_stress_suite_passed
case_count = 4
max_div_after_projection = 7.25737825230621e-07
min_q_margin = 0.09639730366722291
max_closure_iter = 12
max_closure_grad_norm = 8.748478287730134e-07
closure_reset_count = 89
closure_line_search_failure_count = 0
closure_failure_count = 0
newton_failure_count = 0
runtime_total = 2.665096333333334
```

Per-case results:

| case | success | threshold_pass | q_admissible | min_q_margin | max_div_after_projection | max_closure_iter | closure_reset_count |
| --- | --- | --- | --- | --- | --- | --- | --- |
| stress_01_moderate_q_amplitude | 1 | 1 | 1 | 0.2841649828556258 | 3.854624152676823e-07 | 10 | 11 |
| stress_02_near_boundary_but_admissible_q | 1 | 1 | 1 | 0.09639730366722291 | 7.25737825230621e-07 | 12 | 32 |
| stress_03_velocity_vortex_stronger | 1 | 1 | 1 | 0.3092793161457075 | 2.277909912296635e-07 | 8 | 16 |
| stress_04_mixed_qv_with_tighter_newton_tol | 1 | 1 | 1 | 0.3094809798467701 | 1.564198416109481e-07 | 8 | 30 |

The near-boundary stress case stayed admissible and did not use relaxed thresholds.

## 6. Optional Manual N32 Status

Added helper:

```matlab
case32 = BE2_run_periodic_bounded_n32_manual_case(opts)
```

Round 40 default status:

```text
n32_status = not_run_by_default_manual_only
```

The manual `n=32` helper is intentionally not part of the full test suite. It supports explicit manual runs with an optional runtime cap and records success/failure reasons.

## 7. Saved-Result Status Reader

Formal artifact run read existing saved MAT/CSV/MD artifacts without rerunning solver.

Generated:

```text
reports/periodic_solver_status_from_saved_round40.md
```

Result:

```text
source_file_count = 14
success_count = 7
failure_count = 0
max_div_after_projection = 3.800380353740062e-07
min_q_margin = 0.30815737111252
closure_failure_count = 0
newton_failure_count = 0
production_candidate_periodic_solver = true
production_validated = false
pressure_diagnostic_only = true
```

## 8. Robustness Summary Report

Generated:

```text
reports/periodic_solver_robustness_round40.md
```

The report includes:

- multi-restart chain result;
- compact parameter sweep result;
- closure/Newton stress suite result;
- optional manual `n=32` status;
- saved-result status reader;
- pressure diagnostic-only policy;
- maturity status;
- limitations;
- next recommendations.

Maturity status remains:

```text
periodic_solver_status = production_candidate_periodic_solver
production_validated = false
```

## 9. Pressure Diagnostic-Only Confirmation

Round 40 keeps pressure out of primary pass/fail:

- multi-restart primary norm uses only `q_l2`, `v_l2`, and `combined_qv_l2`;
- `p_zero_mean_l2` is reported separately;
- saved-result status and robustness reports state pressure diagnostic-only;
- no pressure quantity is included in q/v combined acceptance.

## 10. No-Formula-Change Audit

`test_BE2_round40_no_formula_change` passed:

```text
checked_new_file_count = 16
checked_source_file_count = 12
residual_mutation_inf = 0
jvp_mutation_inf = 0
startup_jvp_relative_error = 2.669846050712986e-11
round39_production_validated = 0
bfgs_same = 1
linesearch_same = 1
quasi_entropy4_same = 1
production_validated = 0
forbidden_path_touched = 0
```

The source scan over `src/solver` found no forbidden production numerical-differencing patterns.

## 11. Forbidden Files And Paths

Not modified:

- Round 04/05/06 second-order residual formulas.
- Round 10/11 analytic JVP formulas.
- Full-parameter startup residual/JVP formulas.
- Closure BFGS + LineSearch math path.
- `../matlab`.
- Dirichlet/LGL solver paths.
- L2 fixtures/reports.

No production matvec based on residual differencing was added.

## 12. Test Results

Targeted Round 40 tests:

```text
test_BE2_periodic_multi_restart_chain_test: PASS
test_BE2_periodic_compact_parameter_sweep: PASS
test_BE2_periodic_closure_newton_stress_suite: PASS
test_BE2_periodic_status_from_saved_results: PASS
test_BE2_periodic_robustness_report_summary: PASS
test_BE2_round40_no_formula_change: PASS
```

Full suite:

```text
Running 226 BE2 tests...
All BE2 tests passed.
TEST_COUNT = 226
```

`checkcode` on the seven new solver helpers and six new tests returned zero messages.

## 13. Uncertainties

- Long-time validation remains outside this round.
- True large-grid validation remains outside this round.
- The compact sweep is not a broad parameter study.
- Stress cases are bounded smoke cases, not adversarial proof of robustness.
- Manual `n=32` was not run by default.
- Dirichlet/LGL remains outside this periodic workflow.
- Runtime numbers are local diagnostics, not stable benchmarks.

## 14. Next-Round Suggestions

1. Add a capped optional manual `n=32` run artifact if runtime is acceptable.
2. Add a longer bounded restart chain with explicit progress reporting and runtime cap.
3. Add a richer saved-artifact status reader for multi-run bundles with mixed success/failure.
4. Add a small but systematic stress matrix combining near-boundary q, stronger velocity, and mild parameter variation.

Final Round 40 status:

```text
periodic BE2 solver is a bounded, restart-chain-tested, diagnostics-exportable,
compact-parameter-smoke-tested production-candidate workflow.
```

It is not a fully production-validated solver.
