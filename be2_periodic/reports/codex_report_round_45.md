# Codex Report Round 45: Fine-Grained Passive Profiling

## Executive Status

Round 45 implemented fine-grained passive profiling for the periodic BE2 production-candidate workflow.

- `production_validated = false`
- `pressure_diagnostic_only = true`
- Status remains `not fully production-validated`.
- The profiling instrumentation is passive and diagnostic-only.
- The second-order residual/JVP, startup residual/JVP, closure BFGS plus Wolfe LineSearch, and projection formula were not intentionally changed.
- No finite-difference production JVP, no residual-differencing matvec, no Dirichlet/LGL work, and no `../matlab` edits were introduced.

## Scope

The goal was not to optimize the solver yet. The goal was to expose where time is spent inside the current periodic BE2 production-candidate path while preserving numerical behavior.

Implemented timing coverage:

- analytic JVP operator applications
- GMRES operator call timing and iteration metadata
- residual evaluator calls
- closure construction
- pointwise closure BFGS work
- M4 block assembly inside closure
- projection timing
- diagnostics collection timing
- export/save timing

Important interpretation rule: timers are nested, not exclusive. For example, `closure_total` includes pointwise closure and block assembly work, and `gmres_operator_calls` mirrors analytic JVP apply timing. Stage fractions are diagnostic, not a strict wall-clock partition.

## Modified Existing Files

Core option/export plumbing:

- `src/solver/BE2_make_periodic_solver_options.m`
- `src/config/BE2_default_options.m`
- `src/solver/BE2_save_periodic_run_lightweight.m`

Passive timing insertion points:

- `src/jvp/BE2_make_jvp_operator_periodic.m`
- `src/solver/BE2_newton_smoke_solve.m`
- `src/solver/BE2_newton_proposal_once.m`
- `src/solver/BE2_line_search_newton_proposal.m`
- `src/solver/BE2_gmres_solve_jvp_correction.m`
- `src/residual/BE2_make_Q_residual_context_periodic.m`
- `src/closure/BE2_closure_solve_from_q.m`
- `src/closure/BE2_closure_single_Qmat.m`
- `src/solver/BE2_step2_newton_smoke.m`
- `src/solver/BE2_run_periodic_case.m`

## New Round 45 Files

Documentation and protocols:

- `docs/FINE_GRAINED_PROFILING_PROTOCOL.md`
- `docs/JVP_GMRES_TIMING_POLICY.md`
- `docs/CLOSURE_POINTWISE_TIMING_POLICY.md`
- `docs/PROFILING_ON_OFF_EQUIVALENCE_PROTOCOL.md`
- `docs/ROUND45_HOTSPOT_TRIAGE_SPEC.md`

Solver helpers:

- `src/solver/BE2_periodic_profile_context.m`
- `src/solver/BE2_periodic_profile_accumulator.m`
- `src/solver/BE2_periodic_timed_function_call.m`
- `src/solver/BE2_profiled_jvp_operator_wrapper.m`
- `src/solver/BE2_profiled_residual_evaluator_wrapper.m`
- `src/solver/BE2_profiled_closure_wrapper.m`
- `src/solver/BE2_run_periodic_fine_profiled_case.m`
- `src/solver/BE2_compare_profile_on_off_equivalence.m`
- `src/solver/BE2_periodic_fine_hotspot_report.m`
- `src/solver/BE2_periodic_round45_summary.m`

Examples:

- `examples/run_BE2_periodic_fine_profiled_case.m`
- `examples/run_BE2_periodic_profile_on_off_equivalence.m`
- `examples/run_BE2_periodic_fine_hotspot_report.m`

Tests:

- `tests/test_BE2_periodic_profile_context.m`
- `tests/test_BE2_periodic_profile_accumulator.m`
- `tests/test_BE2_profiled_jvp_operator_wrapper.m`
- `tests/test_BE2_profiled_residual_evaluator_wrapper.m`
- `tests/test_BE2_profiled_closure_wrapper.m`
- `tests/test_BE2_run_periodic_fine_profiled_case.m`
- `tests/test_BE2_compare_profile_on_off_equivalence.m`
- `tests/test_BE2_periodic_fine_hotspot_report.m`
- `tests/test_BE2_round45_no_formula_change.m`

## Generated Artifacts

- `reports/round45_results.mat`
- `reports/periodic_solver_runs/round45_fine_profiled_n16_case.mat`
- `reports/round45/fine_profile_summary.csv`
- `reports/round45/fine_profile_summary.md`
- `reports/round45/profile_on_off_equivalence.md`
- `reports/round45/fine_hotspot_report.csv`
- `reports/round45/fine_hotspot_report.md`
- `reports/round45/safe_optimization_recommendations_round45.md`
- `reports/periodic_solver_round45_summary.md`
- `reports/round45_full_suite.log`

## Implementation Summary

Round 45 added profiling flags to the periodic solver options. Fine profiling is off unless explicitly enabled through the profiled case/helper path. The lower-level timing switches are present in options so the same mechanism can be reused consistently.

The profiling data path uses a persistent accumulator keyed by `profile_id`. This avoids relying on deep nested MATLAB struct mutation, which is fragile because structs are pass-by-value. The accumulator is diagnostic-only: profile counters and timings do not enter residuals, JVPs, closure solves, projection, Newton updates, or acceptance decisions.

Wrapper checks and profile on/off equivalence confirm that turning profiling on does not alter the computed state for the small deterministic equivalence case.

## Formal Fine-Profiled Run

Source artifact: `reports/round45/fine_profile_summary.md`

- `case_name`: `round45_fine_profiled_n16_case`
- `Nx`: 16
- `Ny`: 16
- `num_steps_completed`: 6
- `success`: 1
- `conclusion`: `fine_profiled_case_completed`
- `runtime_total`: 32.82653791666667
- `runtime_per_step`: 5.471089652777778
- `max_div_after_projection`: 6.933023402403967e-11
- `min_q_margin`: 0.3083204834043133
- `max_closure_iter`: 8
- `max_closure_grad_norm`: 9.01701951470609e-07
- `closure_failure_count`: 0
- `newton_failure_count`: 0
- `mean_newton_iterations`: 2
- `mean_gmres_iterations`: 9.333333333333334
- `max_gmres_iterations`: 11

## Timing Summary

Source artifact: `reports/round45/fine_profile_summary.md`

| Stage | Total time | Calls | Mean time | Max time |
| --- | ---: | ---: | ---: | ---: |
| analytic JVP apply | 15.285207625 | 65 | 0.2351570403846154 | 0.29285925 |
| GMRES operator calls | 15.285207625 | 65 | 0.2351570403846154 | 0.29285925 |
| residual evaluation | 12.670934625 | 55 | 0.2303806295454545 | 0.2811189166666667 |
| closure total | 29.56530804166668 | 135 | 0.2190022817901235 | 0.2777725 |
| closure pointwise BFGS | 12.25496308333333 | 34816 | 0.0003519922760608149 | 0.05734029166666667 |
| closure block assembly | 8.040337625000026 | 34816 | 0.0002309380062327673 | 0.02517116666666667 |
| projection | 0.003314458333333333 | 5 | 0.0006628916666666666 | 0.0009177499999999999 |
| diagnostics | 0.003641375 | 6 | 0.0006068958333333333 | 0.001154916666666667 |
| export | 0.020189625 | 1 | 0.020189625 | 0.020189625 |

The observed hotspot rank was:

`analytic_jvp_apply, gmres_operator_calls, residual_evaluation, closure_pointwise_bfgs, closure_block_assembly, export, diagnostics, projection, unknown_inner_solver`

## Profile On/Off Equivalence

Source artifact: `reports/round45/profile_on_off_equivalence.md`

- `success`: 1
- `reason`: `profile_on_off_equivalent`
- `Nx`: 4
- `Ny`: 4
- `num_steps`: 3
- `q_l2`: 0
- `v_l2`: 0
- `combined_qv_l2`: 0
- `p_zero_mean_l2`: 0
- `tolerance`: 1e-12
- `pressure_diagnostic_only`: 1
- `production_validated`: 0

This is the main numerical guard for the profiling instrumentation: the profile-on and profile-off trajectories matched exactly within the recorded metrics for this small deterministic case.

## Hotspot Report

Source artifact: `reports/round45/fine_hotspot_report.md`

- `conclusion`: `fine_profile_indicates_jvp_gmres_hotspot`
- `hotspot_rank`: analytic JVP apply, GMRES operator calls, residual evaluation, closure pointwise BFGS, closure block assembly, export, diagnostics, projection, unknown inner solver

The main actionable result is that JVP/GMRES operator work is the first place to inspect for safe performance work. Closure pointwise BFGS and closure block assembly remain important secondary targets, but because closure timing is nested inside residual/JVP work, these should be interpreted as diagnostic timing layers.

## Safe Optimization Recommendations

Source artifact: `reports/round45/safe_optimization_recommendations_round45.md`

Allowed next steps that preserve mathematical semantics:

- instrument GMRES operator call allocation
- preallocate temporary arrays in JVP apply
- cache FFT wave-number arrays
- cache constant spectral operators
- reduce diagnostics sampling frequency
- batch export after run
- avoid heavy closure block saving
- profile closure warm-start behavior
- audit vectorization of closure block assembly

Audit result:

- `forbidden_recommendations_detected`: 0

## Formula and Boundary Audit

Round 45 kept the mathematical path unchanged:

- second-order residual/JVP unchanged by design
- startup residual/JVP unchanged by design
- closure solver remains BFGS plus Wolfe LineSearch
- projection formula unchanged
- profiling data does not enter numerical formulas
- no finite-difference production JVP was introduced
- no residual-differencing matvec was introduced
- no Dirichlet/LGL scope was added
- no `../matlab` path was edited

The Round 45 no-formula-change test passed inside the final full suite:

- `test_BE2_round45_no_formula_change ... PASS`
- `profile_equivalence_success = 1`
- `production_validated = 0`
- `forbidden_path_touched = 0`

Additional touched-core-source forbidden-pattern scan over the Round 45 touched files returned zero matches for:

`finite-difference|finite difference|residual-differencing|trust-region|fminunc|../matlab`

Note: a broad whole-`src` scan still finds older negative comments such as "No finite-difference" in unrelated source files. Those are documentation comments, not Round 45 production finite-difference matvecs.

## Verification

Full suite command:

```text
/Applications/MATLAB_R2025b.app/bin/matlab -batch "diary(fullfile('reports','round45_full_suite.log')); startup_be2; results=run_all_tests_be2(); fprintf('TEST_COUNT=%d\n', numel(fieldnames(results))); fprintf('FAILURE_COUNT=0\n'); diary off;"
```

Final full-suite result:

```text
All BE2 tests passed.
TEST_COUNT = 261
FAILURE_COUNT = 0
```

The final log is saved at:

- `reports/round45_full_suite.log`

Round 45 `checkcode` result for the touched/new MATLAB file set:

```text
CHECKCODE_TOTAL = 0
```

## Limitations and Uncertainty

- This is a profiling round, not a production-validation round.
- The solver remains `not fully production-validated`.
- Pressure remains diagnostic-only; pressure metrics are not a production validation claim.
- Timing stages are nested, not exclusive, so percentages should not be added as if they partition total runtime.
- The formal fine-profiled case is `n16` for 6 steps; it identifies hotspots but does not establish large-grid scaling.
- Existing velocity-order diagnostics still point to reference-solution limitations in the broader test suite; this was not the target of Round 45.

## Recommended Round 46 Direction

The safest next round is an optimization-preparation round, not yet a formula-changing optimization round:

- isolate allocations inside analytic JVP / GMRES operator calls
- add lightweight allocation counters or targeted per-substage timers inside JVP apply
- prototype preallocation/caching behind a flag
- rerun profile on/off equivalence after each performance change
- preserve `production_validated = false` until a separate production-validation protocol is completed
- preserve `pressure_diagnostic_only = true`
