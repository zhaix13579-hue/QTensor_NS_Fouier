# Codex Report Round 46: JVP/GMRES Performance Preparation

## Executive Status

Round 46 added allocation audit, coarse JVP substage profiling, spectral-operator reuse audit, and a default-off safe cache/preallocation prototype for the periodic BE2 production-candidate workflow.

- `production_validated = false`
- `pressure_diagnostic_only = true`
- Status remains `not fully production-validated`.
- The solver can now be described as a medium-grid-bounded, resumable, passively-profiled, performance-audited production-candidate workflow.
- This is not a fully production-validated solver.

No mathematical formulas were intentionally changed:

- second-order residual/JVP formulas unchanged
- startup residual/JVP formulas unchanged
- closure BFGS plus Wolfe LineSearch unchanged
- pressure projection formula unchanged
- no finite-difference production JVP introduced
- no residual-differencing matvec introduced
- no Dirichlet/LGL work added
- no `../matlab` edits

## Modified Existing Files

- `src/config/BE2_default_options.m`
- `src/solver/BE2_make_periodic_solver_options.m`
- `src/solver/BE2_periodic_profile_context.m`
- `src/solver/BE2_periodic_profile_accumulator.m`
- `src/solver/BE2_profiled_jvp_operator_wrapper.m`
- `src/solver/BE2_run_periodic_case.m`

The existing files only gained default-off Round 46 flags, profile stage names, wrapper-side JVP substage timing, and optional construction of a safe cache object when explicitly requested.

## New Round 46 Files

Documentation:

- `docs/JVP_GMRES_ALLOCATION_AUDIT_PROTOCOL.md`
- `docs/JVP_SUBSTAGE_TIMING_SPEC.md`
- `docs/SAFE_CACHE_PREALLOCATION_POLICY.md`
- `docs/CACHE_ON_OFF_EQUIVALENCE_PROTOCOL.md`
- `docs/ROUND46_PERFORMANCE_PREPARATION_SUMMARY_SPEC.md`

Helpers:

- `src/solver/BE2_jvp_gmres_allocation_audit.m`
- `src/solver/BE2_profile_jvp_apply_substages.m`
- `src/solver/BE2_audit_spectral_operator_reuse.m`
- `src/solver/BE2_make_periodic_safe_cache.m`
- `src/solver/BE2_compare_cache_on_off_equivalence.m`
- `src/solver/BE2_run_periodic_jvp_gmres_audit_case.m`
- `src/solver/BE2_round46_performance_preparation_report.m`

Examples:

- `examples/run_BE2_periodic_jvp_gmres_audit_case.m`
- `examples/run_BE2_periodic_cache_equivalence.m`
- `examples/run_BE2_periodic_round46_performance_preparation.m`

Tests:

- `tests/test_BE2_jvp_gmres_allocation_audit.m`
- `tests/test_BE2_profile_jvp_apply_substages.m`
- `tests/test_BE2_audit_spectral_operator_reuse.m`
- `tests/test_BE2_make_periodic_safe_cache.m`
- `tests/test_BE2_compare_cache_on_off_equivalence.m`
- `tests/test_BE2_run_periodic_jvp_gmres_audit_case.m`
- `tests/test_BE2_round46_no_formula_change.m`

## Generated Artifacts

- `reports/round46_results.mat`
- `reports/periodic_solver_runs/round46_jvp_gmres_audit_case.mat`
- `reports/round46/jvp_gmres_allocation_audit.md`
- `reports/round46/jvp_substage_timing.csv`
- `reports/round46/spectral_operator_reuse_audit.md`
- `reports/round46/cache_on_off_equivalence.md`
- `reports/round46/performance_preparation_summary.md`
- `reports/periodic_solver_round46_summary.md`
- `reports/round46_full_suite.log`

## Formal Audit Case

Source: `reports/round46/performance_preparation_summary.md`

- `Nx`: 16
- `Ny`: 16
- `num_steps_completed`: 4
- `success`: 1
- `reason`: completed
- `conclusion`: `jvp_gmres_audit_case_completed`
- `runtime_total`: 21.83740045833333
- `runtime_per_step`: 5.459350114583334
- `forbidden_candidates_detected`: 0
- `pressure_diagnostic_only`: 1
- `production_validated`: 0

## JVP Substage Timing

Source: `reports/round46/jvp_substage_timing.csv`

| field | value |
| --- | ---: |
| `unpack_time` | 0.002220041666666667 |
| `core_apply_time` | 9.916659250000002 |
| `pack_time` | 0.0004334583333333333 |
| `total_time` | 9.921579500000002 |
| `call_count` | 39 |

The current split is intentionally coarse:

```text
fine internal JVP split remains partial
```

The profiler does not copy or reimplement the analytic JVP formula. It measures wrapper-side unpack/core/pack costs and leaves detailed internal JVP terms for a future lower-level instrumentation round.

## GMRES/JVP Allocation Audit

Source: `reports/round46/jvp_gmres_allocation_audit.md`

- `grid_size`: `[16 16]`
- `num_matvec_calls`: 39
- `mean_jvp_apply_time`: 0.2542733141025642
- `max_jvp_apply_time`: 0.3178764166666667
- `estimated_temp_array_count`: 156
- `pack_unpack_count`: 78
- `repeated_operator_build_count`: 0
- `repeated_fft_wavenumber_build_count`: 0
- `repeated_closure_block_build_count`: 20992
- `forbidden_candidates_detected`: 0

Interpretation:

- The main localized cost remains JVP/GMRES operator application.
- Constant FFT/spectral operators are already represented by `ops` and are safe cache candidates.
- Closure block work is repeatedly observed, but it is qbar-dependent and must not be globally cached.
- Allocation audit is counter-based, not a full MATLAB memory-profiler trace.

## Spectral Operator Reuse Audit

Source: `reports/round46/spectral_operator_reuse_audit.md`

- `recommendation`: `safe_to_cache_constant_spectral_operators`
- cacheable items: `kx`, `ky`, `KX`, `KY`, `K2`, `dx`, `dy`, `x`, `y`, derivative multipliers, Poisson inverse multiplier, projection multipliers
- non-cacheable items: q-dependent closure results, q-dependent chemical potential, q-dependent mobility, `N/M4/Q4`, Newton/JVP result vectors, GMRES Krylov vectors, line-search candidate states

Cache invalidation rule:

- invalidate when `Nx`, `Ny`, `Lx`, `Ly`, `dt`, or `rho_s` changes

## Safe Cache/Preallocation Prototype

New helper:

```text
BE2_make_periodic_safe_cache(ops, params, opts)
```

Defaults:

```text
use_safe_cache = false
use_preallocation_buffers = false
```

Allowed prototype contents:

- constant spectral/grid arrays
- derivative multipliers
- projection multipliers
- grid-size metadata
- optional shape-only buffers

Explicit exclusions:

- closure results depending on `qbar`
- chemical potential depending on `q`
- mobility depending on `q`
- `N`, `M4`, `Q4` depending on `q`
- Newton/JVP result vectors
- GMRES Krylov vectors
- line-search candidate states

## Cache On/Off Equivalence

Source: `reports/round46/cache_on_off_equivalence.md`

- `Nx`: 4
- `Ny`: 4
- `num_steps`: 3
- `success`: 1
- `reason`: `cache_on_off_equivalent`
- `q_l2`: 0
- `v_l2`: 0
- `combined_qv_l2`: 0
- `p_zero_mean_l2`: 0
- `tolerance`: 1e-12
- `use_safe_cache_default`: 0
- `use_preallocation_buffers_default`: 0
- `pressure_diagnostic_only`: 1
- `production_validated`: 0

The cache/preallocation prototype stays default-off even though the small equivalence case passes.

## Candidate Classification

A. Can implement next round:

- cache FFT wave-number arrays
- cache constant spectral multipliers
- batch export after run
- reduce diagnostic sampling frequency
- preallocate shape-only packing buffers

B. Needs more audit:

- closure warm-start strategy
- vectorization of closure block assembly
- JVP apply temporary-buffer reuse
- GMRES operator allocation reuse

C. Forbidden:

- change BFGS solver
- change Wolfe LineSearch
- loosen closure/Newton/GMRES tolerance
- finite-difference JVP
- skip pressure projection
- skip q admissibility
- alter residual/JVP formulas
- cache q-dependent closure blocks incorrectly

## No-Formula-Change Audit

Final full-suite Round 46 guard:

- `test_BE2_round46_no_formula_change ... PASS`
- `residual_mutation_inf`: 0
- `jvp_mutation_inf`: 0
- `startup_jvp_relative_error`: 2.669846050712986e-11
- `bfgs_same`: 1
- `linesearch_same`: 1
- `quasi_entropy4_same`: 1
- `cache_equivalence_success`: 1
- `cache_default_off`: 1
- `production_validated`: 0
- `pressure_diagnostic_only`: 1
- `forbidden_path_touched`: 0

Touched-source forbidden-pattern scan over Round 46 source files returned zero matches for:

```text
finite-difference|finite difference|residual-differencing|trust-region|fminunc|../matlab
```

## Verification

`checkcode` on the modified/new Round 46 MATLAB file set:

```text
CHECKCODE_TOTAL = 0
```

Full suite command:

```text
/Applications/MATLAB_R2025b.app/bin/matlab -batch "diary(fullfile('reports','round46_full_suite.log')); startup_be2; results=run_all_tests_be2(); fprintf('TEST_COUNT=%d\n', numel(fieldnames(results))); fprintf('FAILURE_COUNT=0\n'); diary off;"
```

Final result:

```text
All BE2 tests passed.
TEST_COUNT = 268
FAILURE_COUNT = 0
```

## Limitations and Uncertainty

- The JVP split is still partial; fine internal JVP term timing needs future lower-level instrumentation.
- Allocation diagnostics are counter-based estimates, not full heap allocation traces.
- The cache/preallocation prototype is constructed and equivalence-tested, but it is not yet used to rewrite inner kernels.
- Closure block construction remains a major observed count, but those blocks are qbar-dependent and not safe for global caching.
- Pressure remains diagnostic-only and is not included in the primary q/v combined norm.
- The solver remains not fully production-validated.

## Recommended Round 47 Direction

- Add lower-level non-formula-changing timers inside existing JVP component routines.
- Prototype use of cached constant spectral multipliers in one narrow helper behind an explicit flag.
- Add equivalence tests after each cache/preallocation use-site is wired in.
- Audit temporary array reuse in `BE2_pack_unknown_qv` and `BE2_unpack_unknown_qv`.
- Keep `production_validated = false` and `pressure_diagnostic_only = true` until a separate validation round changes that status.
