# Codex Report Round 49

Round 49 implemented the first real default-off safe performance optimization
prototype for the periodic BE2 production-candidate workflow.

The project status after this round is:

```text
periodic BE2 solver is a medium-grid-bounded, memory-for-time-optimized,
closure-parallel-prototyped, pointwise-JVP-audited production-candidate workflow.
```

It is not fully production-validated.

production_validated = false

pressure_diagnostic_only = true

## Modified Existing Files

- `src/config/BE2_default_options.m`
- `src/solver/BE2_make_periodic_solver_options.m`
- `src/closure/BE2_closure_from_qbar_periodic.m`
- `src/residual/BE2_make_Q_residual_context_periodic.m`
- `src/solver/BE2_step_periodic_second_order.m`
- `src/jvp/BE2_jvp_residual_coupled_second_order_periodic.m`
- `src/jvp/BE2_make_jvp_operator_periodic.m`

## New Source Helpers

- `src/solver/BE2_enable_round49_performance_prototype.m`
- `src/solver/BE2_step_local_cache_dependency_hash.m`
- `src/solver/BE2_make_step_local_cache.m`
- `src/solver/BE2_update_step_local_cache.m`
- `src/solver/BE2_invalidate_step_local_cache.m`
- `src/solver/BE2_make_newton_local_jvp_cache.m`
- `src/solver/BE2_invalidate_newton_local_jvp_cache.m`
- `src/solver/BE2_make_gmres_shape_buffers.m`
- `src/solver/BE2_round49_optimization_cases.m`
- `src/solver/BE2_configure_round49_optimization_case.m`
- `src/solver/BE2_compare_round49_optimization_on_off_equivalence.m`
- `src/solver/BE2_run_round49_optimization_benchmark.m`
- `src/solver/BE2_make_round49_optimization_efficiency_display.m`
- `src/solver/BE2_round49_performance_report.m`
- `src/closure/BE2_closure_solve_from_q_parfor_prototype.m`
- `src/closure/BE2_closure_parfor_equivalence_audit.m`
- `src/jvp/BE2_build_pointwise_tensor_blocks_periodic.m`
- `src/jvp/BE2_apply_pointwise_tensor_blocks_periodic.m`
- `src/jvp/BE2_jvp_pointwise_block_equivalence_audit.m`

## New Documentation

- `docs/ROUND49_SAFE_PERFORMANCE_IMPLEMENTATION_PROTOCOL.md`
- `docs/CLOSURE_PARFOR_IMPLEMENTATION_POLICY.md`
- `docs/POINTWISE_BLOCK_JVP_IMPLEMENTATION_POLICY.md`
- `docs/STEP_LOCAL_CLOSURE_CACHE_POLICY.md`
- `docs/NEWTON_LOCAL_JVP_COEFFICIENT_CACHE_POLICY.md`
- `docs/COMBINED_OPTIMIZATION_EQUIVALENCE_PROTOCOL.md`
- `docs/MEMORY_FOR_TIME_IMPLEMENTATION_SUMMARY.md`
- `docs/ROUND49_OPTIMIZATION_EFFICIENCY_DISPLAY_SPEC.md`

## New Examples

- `examples/run_BE2_closure_parfor_equivalence.m`
- `examples/run_BE2_pointwise_block_jvp_equivalence.m`
- `examples/run_BE2_round49_optimization_benchmark.m`
- `examples/run_BE2_round49_efficiency_display.m`

## New Tests

- `tests/test_BE2_enable_round49_performance_prototype.m`
- `tests/test_BE2_closure_solve_from_q_parfor_prototype.m`
- `tests/test_BE2_closure_parfor_equivalence_audit.m`
- `tests/test_BE2_make_step_local_cache.m`
- `tests/test_BE2_update_step_local_cache.m`
- `tests/test_BE2_invalidate_step_local_cache.m`
- `tests/test_BE2_make_newton_local_jvp_cache.m`
- `tests/test_BE2_invalidate_newton_local_jvp_cache.m`
- `tests/test_BE2_build_pointwise_tensor_blocks_periodic.m`
- `tests/test_BE2_apply_pointwise_tensor_blocks_periodic.m`
- `tests/test_BE2_jvp_pointwise_block_equivalence_audit.m`
- `tests/test_BE2_make_gmres_shape_buffers.m`
- `tests/test_BE2_compare_round49_optimization_on_off_equivalence.m`
- `tests/test_BE2_run_round49_optimization_benchmark.m`
- `tests/test_BE2_make_round49_optimization_efficiency_display.m`
- `tests/test_BE2_round49_no_formula_change.m`

## Generated Artifacts

- `reports/round49/closure_parfor_equivalence.md`
- `reports/round49/step_local_cache_summary.md`
- `reports/round49/newton_local_jvp_cache_summary.md`
- `reports/round49/pointwise_block_jvp_equivalence.md`
- `reports/round49/combined_optimization_equivalence.md`
- `reports/round49/optimization_benchmark.csv`
- `reports/round49/optimization_benchmark.md`
- `reports/round49/optimization_efficiency_display.md`
- `reports/round49/optimization_efficiency_display.csv`
- `reports/round49/optimization_efficiency_display.tex`
- `reports/round49/performance_report.md`
- `reports/periodic_solver_round49_summary.md`
- `reports/round49_results.mat`
- `reports/round49_artifact_generation.log`
- `reports/round49_full_suite.log`

## Default-Off Round 49 Flags

All new flags remain default-off:

- `use_round49_performance_prototype = false`
- `use_closure_parfor = false`
- `closure_parallel_backend = "serial"`
- `use_step_local_closure_cache = false`
- `use_step_local_derivative_cache = false`
- `use_newton_local_jvp_cache = false`
- `use_pointwise_tensor_block_jvp = false`
- `use_gmres_shape_buffers = false`

`BE2_enable_round49_performance_prototype` only toggles allow-listed opt-in
flags. It also keeps `production_validated = false` and
`pressure_diagnostic_only = true`.

## Closure / M4tensor Parfor Prototype

Implemented:

```text
BE2_closure_solve_from_q_parfor_prototype
BE2_closure_parfor_equivalence_audit
```

Both serial and parfor-requested paths call the existing single-point closure
path:

```text
BE2_closure_single_Qmat
-> M4tensor_Q
-> BE2_closure_bfgs_linesearch_solver
-> BE2_closure_line_search_wolfe
```

The implementation does not change BFGS, Wolfe LineSearch, closure tolerances,
admissibility projection, or failure handling.

Formal artifact:

- `reports/round49/closure_parfor_equivalence.md`

Result:

- `success = true`
- `reason = parallel_pool_unavailable`
- `backend_used = serial`
- `worker_count = 0`
- `M_l2 = 0`
- `M_inv_l2 = 0`
- `m4P_l2 = 0`
- `B_l2 = 0`
- `serial_failure_count = 0`
- `parallel_failure_count = 0`

The parfor backend was not executed in this environment because no existing
parallel pool was available. The test remains valid because the opt-in path
legally fell back to serial and reported the reason.

## Step-Local Closure Cache

Implemented:

```text
BE2_make_step_local_cache
BE2_update_step_local_cache
BE2_invalidate_step_local_cache
BE2_step_local_cache_dependency_hash
```

The cache stores qbar, projection diagnostics, closure blocks, aliases `m4P`,
`B`, and `Q4`, q margin diagnostics, qbar derivatives, old-state derivatives,
and the exact residual context.

Formal artifact:

- `reports/round49/step_local_cache_summary.md`

Result:

- `step_cache_valid = true`
- `step_cache_reused_same_dependency = true`
- `step_cache_dependency_hash_exists = true`
- `has_qbar = true`
- `has_closure_m4P = true`
- `has_closure_B = true`
- `has_closure_Q4 = true`
- `has_qbar_derivatives = true`
- `has_old_state_derivatives = true`

The update helper now checks the dependency hash before rebuilding, so identical
dependencies reuse the existing cache.

## Newton-Local JVP Cache

Implemented:

```text
BE2_make_newton_local_jvp_cache
BE2_invalidate_newton_local_jvp_cache
```

The cache stores pointwise coefficient blocks and shape metadata only. It does
not cache `JVP(dU)` outputs, GMRES Krylov vectors, preconditioned vectors, or
line-search candidate residuals.

Formal artifact:

- `reports/round49/newton_local_jvp_cache_summary.md`

Result:

- `newton_cache_valid = true`
- `newton_dependency_hash_exists = true`
- `newton_invalidated_flag = true`
- `cached_jvp_result_empty = true`
- `cached_krylov_vectors_empty = true`

## Pointwise Tensor Block JVP

Implemented:

```text
BE2_build_pointwise_tensor_blocks_periodic
BE2_apply_pointwise_tensor_blocks_periodic
BE2_jvp_pointwise_block_equivalence_audit
```

Moved to pointwise blocks in this conservative first prototype:

- Q residual `dq_new` mass block
- momentum residual `rho_s * dv_tilde_new` mass block

Left in the original analytic matrix-free path:

- `Iplus` and `DIplus`
- advection derivatives
- `div_N_mu`
- `div_kappaM4`
- `gradQ_dot_mu`
- viscous spectral derivatives
- pressure/projection FFT terms

Formal artifact:

- `reports/round49/pointwise_block_jvp_equivalence.md`

Result:

- `success = true`
- `jvp_rel_error = 0`
- `jvp_abs_error = 0`
- `q_part_error = 0`
- `v_part_error = 0`
- `split_completeness = partial`
- `uses_finite_difference_jvp = false`
- `uses_global_sparse = false`

This is a partial safe subpath, not a full pointwise rewrite of the analytic
JVP.

## GMRES Shape Buffers

Implemented:

```text
BE2_make_gmres_shape_buffers
BE2_unpack_unknown_qv_buffered
BE2_pack_unknown_qv_buffered
```

The JVP operator attaches shape-only buffers when
`use_gmres_shape_buffers = true`. Wrong-size buffers are rejected. No matvec
result, Krylov vector, preconditioned vector, or nonlinear residual is cached.

## Combined Optimization Equivalence

Formal artifact:

- `reports/round49/combined_optimization_equivalence.md`

Settings:

- `Nx = 8`
- `Ny = 8`
- `num_steps = 4`

Result:

- `reason = round49_optimizations_equivalent`
- all 7 cases succeeded
- all 7 cases were equivalent to baseline
- pressure remained diagnostic-only

Cases:

- baseline
- closure parfor only
- step-local cache only
- Newton-local JVP cache only
- pointwise block JVP only
- GMRES shape buffers only
- combined safe flags

## Optimization Benchmark

Formal artifacts:

- `reports/round49/optimization_benchmark.md`
- `reports/round49/optimization_benchmark.csv`

Settings:

- `Nx = 16`
- `Ny = 16`
- `num_steps = 6`
- `profile_runtime = true`
- `profile_fine_grained = true`

Benchmark conclusion:

```text
parallel_backend_unavailable
```

The benchmark conclusion is driven by the closure parfor backend status: no
existing parallel pool was available, so closure-parfor speedup could not be
validated as a real parfor result.

Measured bounded MATLAB runtimes:

| case | equivalent | runtime_total | runtime_per_step | closure_time | jvp_time | gmres_time | residual_time | speedup |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| baseline | true | 38.59528866666667 | 6.432548111111111 | 35.80743187499999 | 17.95905033333333 | 17.95905033333333 | 15.18298766666666 | 1 |
| closure_parfor_only | true | 36.9089705 | 6.151495083333334 | 34.92146108333333 | 16.98248525 | 16.98248525 | 15.082657375 | 1.045688572285338 |
| step_local_cache_only | true | 3.401490583333334 | 0.5669150972222222 | 1.401900166666667 | 0.6552230000000002 | 0.6552230000000002 | 0.3560412500000001 | 11.34658107118578 |
| newton_local_jvp_cache_only | true | 39.823159125 | 6.637193187499999 | 37.86889858333334 | 18.42537391666667 | 18.42537391666667 | 16.345540625 | 0.9691669248419194 |
| pointwise_block_jvp_only | true | 43.56228575 | 7.260380958333333 | 41.45918145833334 | 20.210172875 | 20.210172875 | 17.94042775 | 0.8859794200919925 |
| gmres_shape_buffers_only | true | 44.14861033333333 | 7.358101722222222 | 41.937510375 | 20.1851565 | 20.1851565 | 18.35514554166667 | 0.8742129905168553 |
| combined_safe_flags | true | 4.035368 | 0.6725613333333333 | 1.67173 | 0.7693980416666666 | 0.7693980416666666 | 0.401108 | 9.564255023746698 |

## Optimization Efficiency Display

Formal artifacts:

- `reports/round49/optimization_efficiency_display.md`
- `reports/round49/optimization_efficiency_display.csv`
- `reports/round49/optimization_efficiency_display.tex`

The display contains the required statement:

```text
All runtime comparisons are MATLAB bounded benchmark results, not production-scale performance guarantees.
```

Recommendations from the display:

- `step_local_cache_only`: `recommend_next_round`
- `newton_local_jvp_cache_only`: `keep_experimental`
- `pointwise_block_jvp_only`: `keep_experimental`
- `gmres_shape_buffers_only`: `keep_experimental`
- `closure_parfor_only`: `parallel_backend_unavailable`
- `combined_safe_flags`: `parallel_backend_unavailable`

## Memory-For-Time Analysis

Round 49 confirms that step-local residual context reuse is the strongest
bounded optimization measured in this environment. The speedup comes from
reusing qbar, closure blocks, derivatives, and exact residual context inside a
step instead of rebuilding them repeatedly for residual/JVP setup.

Newton-local JVP cache and pointwise block storage are structurally useful but
not yet performance-positive in this bounded MATLAB implementation. The current
pointwise block split is intentionally partial.

GMRES shape buffers were equivalent but slower in this bounded benchmark,
likely because MATLAB copy semantics and validation overhead dominate the small
temporary allocation savings at this size.

## Preconditioner Deferred

preconditioner_deferred = true

Recommended after Round 49:

```text
P0 block diagonal spectral-local right preconditioner
```

Reason:

- first stabilize closure parallelism, pointwise block JVP structure, and
  memory-for-time cache boundaries;
- then design a preconditioner against the new cache/JVP structure;
- avoid changing the linear solve path at the same time as cache and JVP
  reorganization.

No production preconditioner was implemented in this round.

## Pressure Diagnostic-Only

Pressure is still diagnostic-only. It is not included in the primary q/v
combined norm. Reported pressure fields use zero-mean diagnostics only.

pressure_diagnostic_only = true

## No-Formula-Change Audit

Round 49 did not change:

- second-order Q residual formula;
- second-order momentum residual formula;
- analytic coupled JVP formulas;
- full-parameter startup residual/JVP formulas;
- closure BFGS update;
- closure Wolfe LineSearch;
- closure tolerances;
- Newton/GMRES tolerances;
- pressure projection policy.

Forbidden scan over Round 49 source/example files found no matches for:

```text
finite-difference
finite difference
residual-differencing
trust-region
fminunc
../matlab
```

No Dirichlet/LGL path was touched. No `../matlab` source was edited.

## Verification

Focused Round 49 tests:

```text
round49_focused_tests_ok
```

Checkcode on new/touched Round 49 MATLAB source:

```text
CHECKCODE_TOTAL=0
```

Full suite:

```text
All BE2 tests passed.
TEST_COUNT=304
FAILURE_COUNT=0
```

Full-suite log:

- `reports/round49_full_suite.log`

## Uncertainties And Limits

- Real parfor speedup was not measured because no existing parallel pool was
  available; the closure parfor path legally fell back to serial and reported
  `parallel_pool_unavailable`.
- The pointwise block JVP split is partial and currently moves only the safest
  local mass blocks.
- `Q4` is present as a cache field for interface completeness, but the existing
  closure path does not expose a separate finite Q4 block in this round.
- Runtime numbers are MATLAB bounded benchmark results, not production-scale
  performance guarantees.
- The workflow remains production-candidate, not fully production-validated.

## Next Round Recommendations

1. Start a controlled parallel pool and rerun the closure parfor benchmark to
   measure real M4tensor/closure parallel speedup.
2. Promote step-local cache into the next experimental configuration, still
   default-off until broader runs confirm stability.
3. Expand pointwise block JVP beyond the local mass blocks only after each
   moved term has an original-vs-subpath equivalence audit.
4. Reassess Newton-local cache and GMRES shape buffers after reducing their
   MATLAB overhead.
5. After the cache/JVP boundaries are stable, prototype the deferred P0
   block-diagonal spectral-local right preconditioner.
