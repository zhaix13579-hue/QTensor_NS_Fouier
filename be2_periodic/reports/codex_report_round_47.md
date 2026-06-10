# Codex Report Round 47

Round 47 added a default-off safe performance optimization prototype for the periodic BE2 production-candidate workflow.  The implementation is intentionally conservative: it adds cache/buffer/export controls and timing wrappers, but does not change the residual formula, analytic JVP formula, startup math, closure BFGS plus Wolfe `LineSearch`, or pressure projection formula.

The solver remains a production-candidate workflow, not fully production-validated.

production_validated = false

pressure_diagnostic_only = true

## Scope

This round implemented and tested:

- constant spectral operator cache access;
- shape-only pack/unpack buffer preallocation;
- batch export and diagnostic sampling controls;
- further JVP component timing;
- safe optimization on/off equivalence;
- safe optimization runtime benchmark;
- final Round 47 reporting artifacts.

Explicitly excluded:

- finite-difference production JVP;
- residual-differencing matvec;
- Dirichlet/LGL work;
- edits to `../matlab`;
- any claim that the periodic BE2 solver is fully production-validated.

## Modified Existing Files

- `src/config/BE2_default_options.m`
- `src/solver/BE2_make_periodic_solver_options.m`
- `src/solver/BE2_run_periodic_case.m`
- `src/solver/BE2_save_periodic_run_lightweight.m`

These files now expose and propagate the Round 47 default-off safe-performance options while preserving the existing default solver behavior.

## New Documentation

- `docs/SAFE_PERFORMANCE_PROTOTYPE_ROUND47.md`
- `docs/CONSTANT_SPECTRAL_CACHE_USE_POLICY.md`
- `docs/SHAPE_ONLY_BUFFER_PREALLOCATION_POLICY.md`
- `docs/BATCH_EXPORT_DIAGNOSTIC_SAMPLING_POLICY.md`
- `docs/OPTIMIZATION_ON_OFF_EQUIVALENCE_PROTOCOL.md`
- `docs/JVP_COMPONENT_TIMING_ROUND47_SPEC.md`

## New Solver Helpers

- `src/solver/BE2_enable_safe_performance_prototype.m`
- `src/solver/BE2_apply_constant_spectral_cache.m`
- `src/solver/BE2_pack_unknown_qv_buffered.m`
- `src/solver/BE2_unpack_unknown_qv_buffered.m`
- `src/solver/BE2_batch_export_periodic_history.m`
- `src/solver/BE2_diagnostic_sampling_policy.m`
- `src/solver/BE2_profile_jvp_component_terms_round47.m`
- `src/solver/BE2_compare_safe_optimization_on_off_equivalence.m`
- `src/solver/BE2_run_periodic_safe_optimization_benchmark.m`
- `src/solver/BE2_round47_safe_performance_report.m`

## New Examples

- `examples/run_BE2_periodic_safe_optimization_equivalence.m`
- `examples/run_BE2_periodic_safe_optimization_benchmark.m`
- `examples/run_BE2_periodic_round47_report.m`

## New Tests

- `tests/test_BE2_enable_safe_performance_prototype.m`
- `tests/test_BE2_apply_constant_spectral_cache.m`
- `tests/test_BE2_pack_unpack_unknown_qv_buffered.m`
- `tests/test_BE2_batch_export_periodic_history.m`
- `tests/test_BE2_diagnostic_sampling_policy.m`
- `tests/test_BE2_profile_jvp_component_terms_round47.m`
- `tests/test_BE2_compare_safe_optimization_on_off_equivalence.m`
- `tests/test_BE2_run_periodic_safe_optimization_benchmark.m`
- `tests/test_BE2_round47_no_formula_change.m`

## Default-Off Flags

Round 47 added these options with default-off behavior:

- `use_safe_performance_prototype = false`
- `safe_performance_selected_flags = strings(0,1)`
- `use_constant_spectral_cache = false`
- `use_shape_only_buffers = false`
- `use_batch_export = false`
- `diagnostic_sampling_stride = 1`
- `profile_jvp_component_terms = false`

The helper `BE2_enable_safe_performance_prototype` only activates selected safe flags when explicitly requested.  `BE2_make_periodic_solver_options` preserves the selected flag list and applies the prototype only when `use_safe_performance_prototype` is true.

## Constant Spectral Cache

`BE2_apply_constant_spectral_cache` provides an audited access layer over constant periodic spectral operator data and multipliers.  It does not cache state-dependent quantities and does not alter the formulas used by residual or JVP evaluation.

The production run wrapper only constructs the cache when the corresponding flag is enabled.

## Shape-Only Buffers

`BE2_pack_unknown_qv_buffered` and `BE2_unpack_unknown_qv_buffered` implement shape-only temporary buffers for unknown `q/v` packing.  The prototype checks expected sizes and rejects incompatible buffers.  The component order matches the original pack/unpack convention exactly.

The buffer path is optional and disabled by default.

## Batch Export And Diagnostic Sampling

`BE2_batch_export_periodic_history` affects saved output organization only.  It does not skip internal time steps, safety checks, residual evaluation, projection, or admissibility checks.

`BE2_diagnostic_sampling_policy` centralizes diagnostic sampling stride decisions.  The default stride is 1, so the default behavior remains full diagnostic recording.

## JVP Component Timing

`BE2_profile_jvp_component_terms_round47` wraps existing JVP operator application to time unpacking, constant-operator access, core apply time, and packing.  It does not reimplement or split the analytic JVP formula.

Measured fixture:

- `unpack_time = 7.583333333333334e-05`
- `constant_operator_access_time = 0.000577375`
- `core_apply_time = 0.02532083333333333`
- `pack_time = 3.529166666666667e-05`
- `total_time = 0.02606383333333333`
- `call_count = 1`
- `split_completeness = partial`

The zero-valued subcomponent slots are deliberate placeholders until a future non-formula-changing timing split can be justified and tested.

## Safe Optimization Equivalence

Generated artifact:

- `reports/round47/safe_optimization_equivalence.md`

Formal equivalence case:

- `Nx = 8`
- `Ny = 8`
- `num_steps = 4`
- `success = 1`
- `reason = safe_optimization_on_off_equivalent`
- `q_l2 = 0`
- `v_l2 = 0`
- `combined_qv_l2 = 0`
- `p_zero_mean_l2 = 0`
- `tolerance = 1e-12`
- `pressure_diagnostic_only = 1`
- `production_validated = 0`

This verifies that default-off plus explicitly enabled safe flags preserve the measured final state in the small deterministic equivalence fixture.

## Safe Optimization Benchmark

Generated artifacts:

- `reports/round47/safe_optimization_benchmark.csv`
- `reports/round47/safe_optimization_benchmark.md`

Benchmark setup:

- `Nx = 16`
- `Ny = 16`
- `num_steps = 6`
- `conclusion = safe_prototype_equivalent_runtime_measured`

Runtime table:

| case | success | equivalent | runtime_total | runtime_per_step | speedup_vs_baseline |
| --- | --- | --- | --- | --- | --- |
| baseline | 1 | 1 | 36.267227 | 6.044537833333333 | 1 |
| constant_spectral_cache_on | 1 | 1 | 34.461258375 | 5.7435430625 | 1.052405765493176 |
| shape_buffers_on | 1 | 1 | 34.47971658333334 | 5.746619430555556 | 1.051842375570184 |
| batch_export_on | 1 | 1 | 34.39487433333333 | 5.732479055555555 | 1.054436967802848 |
| all_safe_flags_on | 1 | 1 | 34.32850591666666 | 5.721417652777777 | 1.056475545077308 |

All enabled safe-optimization cases remained equivalent to baseline in the benchmark fixture.  The measured best case was `all_safe_flags_on`, with about 1.056x speedup versus baseline.

## Generated Round 47 Artifacts

- `reports/round47_results.mat`
- `reports/round47/safe_optimization_equivalence.md`
- `reports/round47/safe_optimization_benchmark.csv`
- `reports/round47/safe_optimization_benchmark.md`
- `reports/round47/jvp_component_timing_round47.csv`
- `reports/round47/jvp_component_timing_round47.md`
- `reports/round47/safe_performance_report.md`
- `reports/periodic_solver_round47_summary.md`
- `reports/periodic_solver_runs/round47_benchmark_*.mat`

## No-Formula-Change Audit

`test_BE2_round47_no_formula_change` passed in the full suite:

- `checked_new_file_count = 19`
- `checked_source_file_count = 10`
- `residual_mutation_inf = 0`
- `jvp_mutation_inf = 0`
- `startup_jvp_relative_error = 2.669846050712986e-11`
- `bfgs_same = 1`
- `linesearch_same = 1`
- `quasi_entropy4_same = 1`
- `optimization_equivalence_success = 1`
- `optimization_flags_default_off = 1`
- `production_validated = 0`
- `pressure_diagnostic_only = 1`
- `forbidden_path_touched = 0`

This confirms that the Round 47 changes did not mutate residual/JVP formula text, closure BFGS policy, Wolfe `LineSearch` policy, or the diagnostic-only pressure policy.

## Forbidden Path And Pattern Status

Focused scan over the Round 47 modified/new source and example file set found no hits for:

- `finite-difference`
- `finite difference`
- `residual-differencing`
- `trust-region`
- `fminunc`
- `../matlab`

The broader repository still contains older reports/tests/documentation that mention these words as audit text.  Those older mentions are not Round 47 production code paths.

## Validation

MATLAB checkcode over the Round 47 touched/new MATLAB file set:

CHECKCODE_TOTAL = 0

Focused tests passed before the full suite:

- `test_BE2_enable_safe_performance_prototype`
- `test_BE2_apply_constant_spectral_cache`
- `test_BE2_pack_unpack_unknown_qv_buffered`
- `test_BE2_batch_export_periodic_history`
- `test_BE2_diagnostic_sampling_policy`
- `test_BE2_profile_jvp_component_terms_round47`
- `test_BE2_compare_safe_optimization_on_off_equivalence`
- `test_BE2_run_periodic_safe_optimization_benchmark`
- `test_BE2_round47_no_formula_change`
- `test_BE2_make_periodic_solver_options`
- `test_BE2_run_periodic_case_smoke`

Full suite command:

```matlab
startup_be2;
results = run_all_tests_be2();
```

Full suite result:

TEST_COUNT = 277

FAILURE_COUNT = 0

The full MATLAB log ended with `All BE2 tests passed.`

## Current Status

Round 47 successfully added a safe, default-off performance prototype around the periodic BE2 production-candidate workflow.  It has small-case on/off equivalence, a measured benchmark, JVP timing, checkcode cleanliness, forbidden-pattern audit coverage, and a full-suite pass.

The correct status remains:

- production_validated = false
- pressure_diagnostic_only = true
- safe_optimization_on_off_equivalent
- safe_prototype_equivalent_runtime_measured
- split_completeness = partial

## Limitations

- The benchmark is a small deterministic MATLAB benchmark, not a production-scale timing campaign.
- `split_completeness = partial`; the JVP timing wrapper intentionally avoids formula-level decomposition.
- The speedup is measured in one local run and should be treated as preliminary.
- Batch export changes saved output behavior only; it is not a numerical acceleration of residual/JVP math.
- Pressure remains diagnostic-only and should not be used as a production validation metric.

## Suggested Round 48 Directions

- Repeat the safe-optimization benchmark across several medium grids and random seeds while preserving equivalence checks.
- Decide whether constant spectral cache and shape-only buffers should remain experimental flags or graduate into a documented recommended performance profile.
- Add allocation/memory diagnostics around pack/unpack and operator application if MATLAB profiling shows allocation pressure.
- Keep pressure diagnostic-only until a separate pressure validation protocol exists.
- Keep `production_validated = false` until there is a larger-grid, reproducible, documented production validation campaign.
