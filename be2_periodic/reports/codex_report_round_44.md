# Codex Report Round 44

Date: 2026-06-09

Round 44 goal: add runtime profiling infrastructure, an `Nx=Ny=32` resumable bounded long-run workflow, a saved n32 trend reader, runtime scaling exports, and safe hotspot recommendations for the periodic BE2 production-candidate solver.

The solver status remains:

```text
periodic_solver_status = production_candidate_periodic_solver
production_validated = false
pressure_diagnostic_only = true
```

This is bounded profiling and resumable-run evidence for the periodic solver. It is not fully production-validated.

## 1. Scope Guardrails

No second-order residual formula, analytic JVP formula, full-parameter startup residual/JVP formula, closure BFGS path, or closure LineSearch path was intentionally changed for Round 44.

The Round 44 implementation is limited to passive timing, run wrappers, saved-artifact readers, exports, examples, tests, and documentation. It does not add finite-difference production JVPs, residual-differencing matvecs, Dirichlet/LGL second-order work, or changes to the original `../matlab` tree. Pressure remains diagnostic-only and is not included in the primary q/v combined norm.

Git status could not be used in this checkout because `/Users/haixin/Desktop/project_root` is not currently detected as a git repository by `git status`.

## 2. Modified Existing Files

- `src/solver/BE2_make_periodic_solver_options.m`
  - Added `opts.profile_runtime = false` as a default off switch.
- `src/solver/BE2_save_periodic_run_lightweight.m`
  - Added `profile_runtime` to the lightweight saved public options.

## 3. New Round 44 Files

Docs:

- `docs/RUNTIME_PROFILING_PROTOCOL.md`
- `docs/N32_RESUMABLE_LONG_RUN_PROTOCOL.md`
- `docs/SAVED_N32_TREND_READER_SPEC.md`
- `docs/PERFORMANCE_HOTSPOT_REPORT_SPEC.md`
- `docs/SAFE_OPTIMIZATION_RECOMMENDATIONS_POLICY.md`

Solver / profiling helpers:

- `src/solver/BE2_periodic_runtime_timer.m`
- `src/solver/BE2_periodic_profiled_step_wrapper.m`
- `src/solver/BE2_run_periodic_profiled_case.m`
- `src/solver/BE2_run_periodic_n32_resumable_long_case.m`
- `src/solver/BE2_periodic_saved_n32_trend_reader.m`
- `src/solver/BE2_periodic_runtime_scaling_report.m`
- `src/solver/BE2_periodic_hotspot_recommendations.m`
- `src/solver/BE2_periodic_round44_summary.m`

Examples:

- `examples/run_BE2_periodic_profiled_case.m`
- `examples/run_BE2_periodic_n32_resumable_long_case.m`
- `examples/run_BE2_periodic_runtime_scaling_report.m`

Tests:

- `tests/test_BE2_periodic_runtime_timer.m`
- `tests/test_BE2_periodic_profiled_step_wrapper.m`
- `tests/test_BE2_run_periodic_profiled_case.m`
- `tests/test_BE2_run_periodic_n32_resumable_long_case_smoke.m`
- `tests/test_BE2_periodic_saved_n32_trend_reader.m`
- `tests/test_BE2_periodic_runtime_scaling_report.m`
- `tests/test_BE2_periodic_hotspot_recommendations.m`
- `tests/test_BE2_round44_no_formula_change.m`

## 4. Generated Round 44 Artifacts

- `reports/round44_results.mat`
- `reports/periodic_solver_round44_summary.md`
- `reports/round44/profiled_runtime_summary.csv`
- `reports/round44/profiled_runtime_summary.md`
- `reports/round44/n32_resumable_summary.csv`
- `reports/round44/n32_resumable_summary.md`
- `reports/round44/n32_saved_trend_summary.csv`
- `reports/round44/n32_saved_trend_summary.md`
- `reports/round44/runtime_scaling_report.md`
- `reports/round44/hotspot_recommendations.md`
- `reports/round44_full_suite.log`
- `reports/periodic_solver_runs/round44_profiled_n16_case.mat`
- `reports/periodic_solver_runs/round44_n32_resumable_long_segment_01.mat`
- `reports/periodic_solver_runs/round44_n32_resumable_long_segment_02.mat`
- `reports/periodic_solver_runs/round44_n32_resumable_long_segment_03.mat`

The exports are lightweight. They do not export heavy closure blocks, dense JVP matrices, or Krylov vectors.

## 5. Profiled N16 Run

Formal artifact:

```text
reports/periodic_solver_runs/round44_profiled_n16_case.mat
reports/round44/profiled_runtime_summary.md
reports/round44/profiled_runtime_summary.csv
```

Configuration:

```text
Nx = 16
Ny = 16
num_steps = 8
initial_case = case_03_mixed_qv_smooth
profile_runtime = true
save_lightweight = true
output_stride = 2
runtime_cap_seconds = 600
output_basename = round44_profiled_n16_case
```

Result:

```text
success = 1
reason = completed
conclusion = profiled_case_completed
runtime_total = 34.56897308333333
runtime_per_step = 4.321121635416667
max_div_after_projection = 7.89278202930565e-11
min_q_margin = 0.3080793922728172
max_closure_iter = 8
max_closure_grad_norm = 9.01701951470609e-07
closure_failure_count = 0
newton_failure_count = 0
mean_newton_iterations = 2
mean_gmres_iterations = 9.25
max_gmres_iterations = 11
pressure_diagnostic_only = 1
production_validated = 0
```

Timing by stage:

```text
startup_total = 1.036757708333333
closure_total = 0
closure_pointwise_total = 0
residual_assembly_total = 0
jvp_setup_total = 0
gmres_total = 0
newton_total = 0
projection_total = 0
diagnostics_total = 0.00371075
export_total = 0.03457008333333333
step_total = 33.25379829166667
inner_solver_total = 33.25379829166667
run_total = 34.46936195833333
```

Timing fractions:

```text
startup_total = 0.03007765880861297
diagnostics_total = 0.0001076535737587938
export_total = 0.001002922055102782
step_total = 0.9647349530827974
inner_solver_total = 0.9647349530827974
run_total = 1
```

Interpretation: the available Round 44 timing is passive outer-wrapper timing. It shows that the step/inner-solver path dominates, but it does not yet split closure, residual assembly, JVP setup, GMRES, Newton, and projection with reliable internal timers.

## 6. N32 Resumable Bounded Long Run

Formal artifact:

```text
reports/round44/n32_resumable_summary.md
reports/round44/n32_resumable_summary.csv
reports/periodic_solver_runs/round44_n32_resumable_long_segment_01.mat
reports/periodic_solver_runs/round44_n32_resumable_long_segment_02.mat
reports/periodic_solver_runs/round44_n32_resumable_long_segment_03.mat
```

Configuration:

```text
Nx = 32
Ny = 32
total_steps = 12
segment_steps = 4
initial_case = case_03_mixed_qv_smooth
save_lightweight = true
save_restart_history = true
output_stride = 1
runtime_cap_seconds_per_segment = 900
output_basename = round44_n32_resumable_long
```

The allowed shortened formal configuration was used: `total_steps = 12`, `segment_steps = 4`. This is longer than the Round 43 n32 capped 8-step run, but it is still bounded evidence rather than true long-time validation.

Result:

```text
success = 1
reason = completed
conclusion = n32_resumable_long_run_completed
total_steps_requested = 12
total_steps_completed = 12
segment_count = 3
runtime_total = 240.7725127083333
runtime_per_step = 20.06437605902778
max_div_after_projection = 3.684739330831708e-10
min_q_margin = 0.307544504794676
max_closure_iter = 8
max_closure_grad_norm = 9.212781043068659e-07
closure_failure_count = 0
newton_failure_count = 0
max_newton_iterations = 2
max_gmres_iterations = 16
threshold_pass = 1
pressure_diagnostic_only = 1
production_validated = 0
```

Segments:

```text
segment 1: completed, success = 1, runtime = 62.31508520833334
segment 2: completed, success = 1, runtime = 86.65419595833333
segment 3: completed, success = 1, runtime = 91.73285641666666
```

Interpretation: the segmented restart workflow completed 12 total n32 steps without closure/Newton failures and without threshold relaxation. Runtime per step increased across later segments in this formal run, so the saved-artifact trend reader and finer internal profiling remain important before optimization.

## 7. Saved N32 Trend Reader

Artifact:

```text
reports/round44/n32_saved_trend_summary.md
reports/round44/n32_saved_trend_summary.csv
```

Result:

```text
source_file_count = 8
run_count = 8
closure_failure_count_total = 0
newton_failure_count_total = 0
conclusion = n32_saved_trends_stable
```

Runs included:

```text
round42_n32_archive_case: total_steps = 4, runtime_per_step = 16.218873, max_gmres = 16
round43_n32_capped_extended: total_steps = 8, runtime_per_step = 18.696499, max_gmres = 16
round44_n32_resumable_long_segment_01: total_steps = 4, runtime_per_step = 15.578771, max_gmres = 16
round44_n32_resumable_long_segment_02: total_steps = 4, runtime_per_step = 21.66319, max_gmres = 16
round44_n32_resumable_long_segment_03: total_steps = 4, runtime_per_step = 22.933171, max_gmres = 16
round42_n32_archive_case CSV: total_steps = 4, runtime_per_step = NaN, max_gmres = 16
round43_n32_capped_extended CSV: total_steps = 8, runtime_per_step = 18.696499, max_gmres = 16
round44_n32_resumable_long CSV: total_steps = 12, runtime_per_step = 20.064376, max_gmres = 16
```

The reader uses saved artifacts only. It does not rerun the solver.

## 8. Runtime Scaling Report

Artifact:

```text
reports/round44/runtime_scaling_report.md
```

Result:

```text
grid_levels = [8 16 32]
runtime_per_step = [1.4401399 4.8960529 18.326583]
runtime_ratio = [1 3.3997066 12.725558]
hotspot_rank = gmres_iterations, closure_pointwise_calls, grid_runtime_growth
conclusion = runtime_scaling_indicates_gmres_hotspot
```

Source rows:

```text
round42_extended_bounded_long: grid = 8, runtime_per_step = 1.440139856770833, max_gmres = 9, max_closure_iter = 9
round43_n16_bounded_long: grid = 16, runtime_per_step = 5.470984231770833, max_gmres = 11, max_closure_iter = 9
round42_n32_archive_case: grid = 32, runtime_per_step = 16.21887254166667, max_gmres = 16, max_closure_iter = 8
round43_n32_capped_extended: grid = 32, runtime_per_step = 18.69649926041667, max_gmres = 16, max_closure_iter = 8
round44_profiled_n16_case: grid = 16, runtime_per_step = 4.321121635416667, max_gmres = 11, max_closure_iter = 8
round44_n32_resumable_long: grid = 32, runtime_per_step = 20.06437605902778, max_gmres = 16, max_closure_iter = 8
```

Interpretation: the bounded cross-grid evidence points first to GMRES/JVP apply cost and closure pointwise calls, not export overhead. The scaling report is not benchmark-stable production scaling because it combines saved bounded runs from different rounds and runtime conditions.

## 9. Safe Hotspot Recommendations

Artifact:

```text
reports/round44/hotspot_recommendations.md
```

The generated recommendation list is diagnostics-only and preserves mathematical semantics:

- profile analytic JVP apply and GMRES matvec allocation
- cache repeated FFT wave-number arrays
- cache constant spectral operators
- reduce diagnostic sampling frequency
- turn off verbose per-step logging by default
- profile closure pointwise calls
- audit closure warm-start strategy
- audit vectorization opportunities in closure block assembly
- avoid saving heavy blocks
- batch CSV/Markdown export after run
- reuse allocation buffers where safe
- add fine-grained passive timing around closure/JVP

Guard result:

```text
forbidden_recommendations_detected = 0
next_round_candidate = profile analytic JVP apply and GMRES matvec allocation
```

The policy explicitly rejects formula-changing suggestions such as replacing BFGS with Newton, replacing Wolfe LineSearch with Armijo-only, loosening closure tolerance, adding finite-difference production JVP, dropping q admissibility, skipping pressure projection, or altering residual/JVP formulas.

## 10. No-Formula-Change Audit

Round 44 full-suite evidence from `test_BE2_round44_no_formula_change`:

```text
checked_new_file_count = 16
checked_source_file_count = 8
residual_mutation_inf = 0
jvp_mutation_inf = 0
startup_jvp_relative_error = 2.669846050712986e-11
round43_production_validated = 0
bfgs_same = 1
linesearch_same = 1
quasi_entropy4_same = 1
production_validated = 0
forbidden_recommendations_detected = 0
forbidden_path_touched = 0
```

Additional boundary audit evidence in the full suite:

```text
production_stepper_file_count = 0
production_solver_file_count = 0
trajectory_runner_file_count = 0
forbidden_matvec_hit_count = 0
dirichlet_second_order_file_count = 0
legendre_derivative_hit_count = 0
```

## 11. Checkcode

Command scope: the 8 Round 44 solver helpers, 3 examples, and 8 tests.

Result:

```text
CHECKCODE_TOTAL = 0
```

## 12. Full Test Suite

Log:

```text
reports/round44_full_suite.log
```

Final result:

```text
All BE2 tests passed.
TEST_COUNT = 252
FAILURE_COUNT = 0
```

The suite includes the Round 44 profiling/resumable/trend/scaling/recommendation tests, the Round 44 no-formula-change audit, previous no-production and no-formula-change audits, restart tests, bounded-run smoke tests, pressure diagnostic tests, and residual/JVP fixture checks.

## 13. Limitations And Uncertainty

- Profiling is still mostly outer-wrapper timing. Fine-grained closure, residual assembly, JVP setup, GMRES, Newton, and projection timing should be added passively in a later round.
- The n32 resumable run is a bounded 12-step run. It is longer than the Round 43 8-step n32 capped run but is not true long-time validation.
- Runtime scaling combines saved bounded artifacts from multiple rounds and runtime contexts. It is useful for hotspot triage, not for benchmark-stable production performance claims.
- `reports/round42_results.mat` was not used as a required source for this report because a one-off attempt in this round crashed MATLAB with a trace trap. The saved n32 trend reader instead used existing CSV/MD and lightweight MAT artifacts that loaded successfully during the formal Round 44 workflow.
- The solver remains a periodic production-candidate workflow only. Dirichlet/LGL second-order validation remains outside this round.

## 14. Next-Round Suggestions

1. Add fine-grained passive timers around analytic JVP apply and GMRES operator calls without changing formulas.
2. Add passive allocation/copy profiling for the GMRES matvec path.
3. Add passive timing around closure pointwise calls and closure block assembly.
4. Audit safe caching of FFT wave-number arrays and constant spectral operators.
5. Keep any speed work behind no-formula-change tests and keep `production_validated = false` until true long-time, true large-grid, broad-parameter, and Dirichlet/LGL validations are complete.
