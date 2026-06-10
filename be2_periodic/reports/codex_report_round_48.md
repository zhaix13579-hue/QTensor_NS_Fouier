# Codex Report Round 48

Round 48 performed a performance-structure and preconditioner-design audit for the periodic BE2 production-candidate workflow.  This round did not recommend a safe optimization profile, did not enable any optimization by default, and did not change the numerical solver path.

The project status after this round is:

```text
periodic BE2 solver is a medium-grid-bounded, passively-profiled,
performance-structure-audited production-candidate workflow.
```

It is not fully production-validated.

production_validated = false

pressure_diagnostic_only = true

## Modified Existing Files

No existing numerical source file was modified.  Round 48 added audit, design, example, documentation, test, and report files only.

## New Documentation

- `docs/DETAILED_PERFORMANCE_DECOMPOSITION_PROTOCOL.md`
- `docs/CLOSURE_M4TENSOR_PARALLELIZATION_AUDIT.md`
- `docs/POINTWISE_TENSOR_JVP_STRUCTURE_AUDIT.md`
- `docs/MATRIX_FREE_VS_GLOBAL_SPARSE_JVP_ANALYSIS.md`
- `docs/NEWTON_GMRES_PRECONDITIONER_DESIGN_NOTES.md`
- `docs/PRECONDITIONER_PROTOTYPE_POLICY.md`
- `docs/REDUNDANT_COMPUTATION_AUDIT_PROTOCOL.md`
- `docs/MEMORY_FOR_TIME_CACHE_STRATEGY.md`
- `docs/CACHE_DEPENDENCY_LEVELS_POLICY.md`
- `docs/STEP_LOCAL_AND_NEWTON_LOCAL_CACHE_POLICY.md`

## New Helpers

- `src/solver/BE2_detailed_step_timing_audit.m`
- `src/solver/BE2_closure_m4tensor_parallel_audit.m`
- `src/solver/BE2_pointwise_tensor_jvp_audit.m`
- `src/solver/BE2_matrix_free_vs_sparse_jvp_audit.m`
- `src/solver/BE2_newton_gmres_preconditioner_design.m`
- `src/solver/BE2_preconditioner_smoke_prototype.m`
- `src/solver/BE2_round48_performance_preconditioner_report.m`
- `src/solver/BE2_redundant_computation_audit.m`
- `src/solver/BE2_cache_dependency_classifier.m`
- `src/solver/BE2_step_local_cache_design.m`
- `src/solver/BE2_newton_local_cache_design.m`
- `src/solver/BE2_redundant_computation_report_summary.m`

## New Examples

- `examples/run_BE2_detailed_step_timing_audit.m`
- `examples/run_BE2_closure_parallel_audit.m`
- `examples/run_BE2_pointwise_jvp_audit.m`
- `examples/run_BE2_preconditioner_design_report.m`

## New Tests

- `tests/test_BE2_detailed_step_timing_audit.m`
- `tests/test_BE2_closure_m4tensor_parallel_audit.m`
- `tests/test_BE2_pointwise_tensor_jvp_audit.m`
- `tests/test_BE2_matrix_free_vs_sparse_jvp_audit.m`
- `tests/test_BE2_newton_gmres_preconditioner_design.m`
- `tests/test_BE2_preconditioner_smoke_prototype.m`
- `tests/test_BE2_redundant_computation_audit.m`
- `tests/test_BE2_cache_dependency_classifier.m`
- `tests/test_BE2_step_local_cache_design.m`
- `tests/test_BE2_newton_local_cache_design.m`
- `tests/test_BE2_round48_no_formula_change.m`

## Generated Artifacts

- `reports/round48/detailed_step_timing_audit.md`
- `reports/round48/closure_parallel_audit.md`
- `reports/round48/pointwise_tensor_jvp_audit.md`
- `reports/round48/matrix_free_vs_sparse_jvp_audit.md`
- `reports/round48/preconditioner_design_notes.md`
- `reports/round48/preconditioner_smoke_summary.md`
- `reports/round48/redundant_computation_audit.md`
- `reports/round48/memory_for_time_cache_strategy.md`
- `reports/periodic_solver_round48_summary.md`
- `reports/round48_results.mat`
- `reports/round48_full_suite.log`

## Detailed Timing Decomposition

Formal artifact:

- `reports/round48/detailed_step_timing_audit.md`

Run settings:

- `Nx = 16`
- `Ny = 16`
- `num_steps = 2`
- `initial_case = case_03_mixed_qv_smooth`

Measured or status-marked fields:

| field | value | field_status |
| --- | ---: | --- |
| `total_runtime` | 8.980977375 | measured |
| `runtime_per_step` | 4.4904886875 | measured |
| `startup_time` | NaN | unavailable |
| `closure_total_time` | 6.738149749999999 | measured |
| `closure_pointwise_bfgs_time` | 2.812869541666678 | measured |
| `closure_m4tensor_time` | 1.799347958333334 | partial |
| `closure_block_assembly_time` | 1.799347958333334 | measured |
| `residual_total_time` | 2.881247875 | measured |
| `residual_fft_derivative_time` | NaN | unavailable |
| `residual_pointwise_tensor_time` | NaN | unavailable |
| `jvp_total_time` | 3.61055875 | measured |
| `jvp_fft_derivative_time` | NaN | unavailable |
| `jvp_pointwise_tensor_time` | NaN | unavailable |
| `jvp_pack_unpack_time` | 0.001212958333333333 | partial |
| `gmres_total_time` | 3.193148875 | measured |
| `gmres_matvec_count` | 13 | measured |
| `newton_total_time` | 9.684955500000001 | partial |
| `projection_time` | 0.001017708333333333 | measured |
| `diagnostics_time` | 0.001682166666666667 | measured |
| `export_time` | 0 | measured |

The `newton_total_time` is partial because current timers are nested.  The audit intentionally marks unavailable fine internal residual/JVP FFT and pointwise-tensor timing fields instead of inventing a split.

Hotspot rank:

1. `analytic_jvp_apply`
2. `gmres_operator_calls`
3. `residual_evaluation`
4. `closure_pointwise_bfgs`
5. `closure_block_assembly`

## Closure / M4tensor Parallelization Audit

Formal artifact:

- `reports/round48/closure_parallel_audit.md`

Result:

- `is_pointwise_independent = true`
- `parallelizable_by_grid_point = true`
- `parfor_default_enabled = false`
- `recommended_parallel_strategy = parfor_over_grid_points_safe_after_equivalence_test`
- `serial_parallel_rel_error = 0`

The audited path is:

```text
BE2_closure_from_qbar_periodic
-> BE2_closure_solve_from_q
-> BE2_closure_single_Qmat
-> M4tensor_Q
-> BE2_closure_bfgs_linesearch_solver
-> BE2_closure_line_search_wolfe
-> quasi_entropy4
```

Conclusion: closure / `M4tensor` is spatially pointwise independent for the current implementation.  Each grid point uses local `Q(x_i,y_j)`, local BFGS variables, and local closure blocks.  The main parallel risks are diagnostic/profiling ordering and any future shared mutable logging.  This round did not enable `parfor` by default.

## Pointwise Tensor JVP Audit

Formal artifact:

- `reports/round48/pointwise_tensor_jvp_audit.md`

Result:

- `can_apply_pointwise_without_sparse = true`
- `requires_fft = true`
- `current_sparse_assembly_detected = false`
- `matrix_free_recommendation = prefer_matrix_free_fft_plus_pointwise_blocks`

The high-order tensor terms are structurally pointwise small-block actions plus spectral derivative operators.  The right production direction is matrix-free FFT derivatives plus pointwise tensor block application.  This does not replace analytic JVP; it only identifies how analytic JVP evaluation can be reorganized in a future default-off implementation.

## Matrix-Free Vs Global Sparse JVP

Formal artifact:

- `reports/round48/matrix_free_vs_sparse_jvp_audit.md`

Result:

- `production_jvp_is_matrix_free = true`
- `global_sparse_jvp_paths = none detected in production JVP/residual files`
- `sparse_memory_estimate = 98304` bytes lower-bound for local blocks at the formal audit size
- `matrix_free_apply_time = 0.1130518333333333`
- `matrix_free_problem_size = 512`
- `recommendation = keep_production_jvp_matrix_free`
- `secondary_recommendation = use_sparse_only_for_small_debug_or_preconditioner`

Answer to "Should we construct a global sparse Jacobian?": no for production JVP.  A sparse or block approximation may be useful only for tiny debug checks or preconditioner construction, and it must remain separate from the exact analytic JVP operator.

## Newton / GMRES Preconditioner Design

Formal artifact:

- `reports/round48/preconditioner_design_notes.md`

Unknown structure:

```text
U = (q1,q2,q3,q4,q5,v1,v2,v3)
J = [Jqq Jqv; Jvq Jvv]
```

Designed candidates:

- `P0_block_diagonal_spectral_local`: `P_Q` plus `P_v`, using Fourier constant-part inversion and local block Jacobi.
- `P1_block_triangular`: P0 plus one approximate Q-v or v-Q coupling block.
- `P2_projection_aware_velocity`: projected spectral Stokes / Helmholtz velocity inverse.

Recommended first prototype:

```text
right_preconditioned_GMRES_with_block_diagonal_spectral_local_P0
```

Preconditioner setup/apply reuse strategy:

- run-constant: spectral wave numbers, derivative multipliers, projection multipliers;
- step-local: qbar closure blocks, old-state derivatives, forcing at the step midpoint;
- Newton-local: local tensor block coefficients, block Jacobi diagonal approximations;
- GMRES matvec: direction fields, FFT temporaries, packed output buffer.

## Preconditioner Smoke Prototype

Formal artifact:

- `reports/round48/preconditioner_smoke_summary.md`

Result:

- `type = right_P0_block_diagonal_spectral_local_smoke`
- `is_default_off = true`
- `uses_exact_jvp = false`
- `uses_approximate_inverse = true`
- `respects_pressure_projection = true`
- `conclusion = preconditioner_design_only_no_apply`

This round added the default-off smoke helper and produced a design-only summary.  It did not turn on a production preconditioner and did not substitute an approximate inverse for the exact analytic JVP.

## Redundant Computation Audit

Formal artifacts:

- `reports/round48/redundant_computation_audit.md`
- `reports/round48/memory_for_time_cache_strategy.md`

Audit summary:

- `item_count = 10`
- `cache_now_safe_count = 2`
- `step_local_count = 5`
- `newton_local_count = 1`
- `shape_buffer_count = 1`
- `conclusion = memory_for_time_candidates_identified`

Highest-priority memory-for-time candidates:

1. Step-local closure block cache: build `M`, `M_inv`, `m4P`, `Q4`, `B`, eigen data, and q-margin diagnostics once per time step from qbar; reuse in residual evaluations, JVP operator construction, and diagnostics; invalidate when qbar changes.
2. Newton-local pointwise JVP coefficient cache: precompute local tensor coefficient blocks once per Newton iteration; apply them pointwise during each GMRES matvec; keep FFT derivative terms matrix-free.
3. Global spectral multiplier cache: run-constant wave numbers, derivative multipliers, Poisson inverse multipliers, projection multipliers, and grid coordinate arrays.
4. GMRES shape-only buffers: direction fields, FFT temporary arrays, and packed output buffers.

Forbidden cache patterns:

- stale qbar closure blocks after qbar changes;
- Newton-local coefficients after Newton state update;
- q-dependent closure tensors as global cache;
- line-search residual reuse without exact candidate identity;
- JVP result reuse across different GMRES directions.

## Direct Answers

1. closure / `M4tensor` can be spatially pointwise parallelized in principle.  Recommended strategy is `parfor_over_grid_points_safe_after_equivalence_test`, not default-on parallelism.
2. High-order tensor JVP terms should remain matrix-free as FFT derivative operators plus pointwise local tensor blocks.  Production global sparse JVP is not recommended.
3. The first Newton/GMRES preconditioner to prototype should be right-preconditioned GMRES with block diagonal spectral-local P0.  P1 and P2 are later candidates if P0 is insufficient.

## No-Formula-Change Audit

`test_BE2_round48_no_formula_change` passed:

- `checked_new_file_count = 16`
- `residual_mutation_inf = 0`
- `jvp_mutation_inf = 0`
- `startup_jvp_relative_error = 2.669846050712986e-11`
- `round47_production_validated = 0`
- `bfgs_same = 1`
- `linesearch_same = 1`
- `quasi_entropy4_same = 1`
- `production_validated = 0`
- `pressure_diagnostic_only = 1`
- `default_preconditioner_enabled = 0`
- `default_parfor_enabled = 0`
- `production_jvp_is_matrix_free = 1`

This confirms that Round 48 did not modify second-order residual formulas, analytic JVP formulas, startup residual/JVP formulas, closure BFGS plus Wolfe LineSearch, pressure projection, or default solver behavior.

## Forbidden File / Path Status

Focused scan over the Round 48 new source and example files found no hits for:

- `finite-difference`
- `finite difference`
- `residual-differencing`
- `trust-region`
- `fminunc`
- `../matlab`
- `parfor(`

Round 48 did not edit the original `../matlab` project, did not add a Dirichlet/LGL second-order path, did not include pressure in the primary q/v combined norm, did not enable parfor by default, and did not enable any preconditioner by default.

## Validation

Focused Round 48 tests passed:

- `test_BE2_detailed_step_timing_audit`
- `test_BE2_closure_m4tensor_parallel_audit`
- `test_BE2_pointwise_tensor_jvp_audit`
- `test_BE2_matrix_free_vs_sparse_jvp_audit`
- `test_BE2_newton_gmres_preconditioner_design`
- `test_BE2_preconditioner_smoke_prototype`
- `test_BE2_redundant_computation_audit`
- `test_BE2_cache_dependency_classifier`
- `test_BE2_step_local_cache_design`
- `test_BE2_newton_local_cache_design`
- `test_BE2_round48_no_formula_change`

MATLAB `checkcode` over the Round 48 new MATLAB source/example/test file set:

```text
CHECKCODE_TOTAL = 0
```

Full suite:

```text
All BE2 tests passed.
TEST_COUNT = 288
FAILURE_COUNT = 0
```

## Limitations

- The timing audit is passive and nested; `newton_total_time` is partial rather than exclusive.
- FFT-vs-pointwise residual/JVP fine timing is not yet instrumented and is explicitly marked unavailable.
- Closure parallelism was audited with serial replay equivalence, not a production parfor run.
- The preconditioner output is design-only by default; no production or default-on preconditioner was added.
- The sparse memory estimate is a lower-bound structural estimate, not a full construction benchmark.
- The solver remains not fully production-validated.

## Recommended Round 49 Priorities

1. Implement a default-off step-local closure block cache with strict invalidation and on/off equivalence tests.
2. Implement a default-off Newton-local JVP pointwise coefficient cache, preserving exact analytic JVP outputs.
3. Add a closure / `M4tensor` parfor smoke prototype with serial-parallel equivalence checks.
4. Add a small-grid P0 right-preconditioned GMRES smoke benchmark.
5. Extend passive timing to separate FFT derivative time from pointwise tensor algebra time without changing formulas.

All Round 49 implementations should remain default-off first, equivalence-tested, and should not loosen tolerances or use stale caches.
