# Round 49 Performance Report

The periodic BE2 solver is a medium-grid-bounded, memory-for-time-optimized, closure-parallel-prototyped, pointwise-JVP-audited production-candidate workflow.

It is not fully production-validated.

- `production_validated`: false
- `pressure_diagnostic_only`: true
- `preconditioner_deferred`: true
- `recommended_after_round49`: P0 block diagonal spectral-local right preconditioner

## Equivalence

- `combined_reason`: round49_optimizations_equivalent
- `combined_safe_flags_equivalent`: 1
- `closure_parfor_reason`: parallel_pool_unavailable
- `pointwise_jvp_rel_error`: 0
- `step_cache_reused_same_dependency`: 1

## Benchmark

- `benchmark_conclusion`: parallel_backend_unavailable
- `efficiency_display`: reports/round49/optimization_efficiency_display.md

All runtime comparisons are MATLAB bounded benchmark results, not production-scale performance guarantees.

| case | equivalent | runtime_after | speedup | recommendation |
| --- | --- | ---: | ---: | --- |
| baseline | 1 | 38.59528866666667 | 1 | inconclusive |
| closure_parfor_only | 1 | 36.9089705 | 1.045688572285338 | parallel_backend_unavailable |
| step_local_cache_only | 1 | 3.401490583333334 | 11.34658107118578 | recommend_next_round |
| newton_local_jvp_cache_only | 1 | 39.823159125 | 0.9691669248419194 | keep_experimental |
| pointwise_block_jvp_only | 1 | 43.56228575 | 0.8859794200919925 | keep_experimental |
| gmres_shape_buffers_only | 1 | 44.14861033333333 | 0.8742129905168553 | keep_experimental |
| combined_safe_flags | 1 | 4.035368 | 9.564255023746698 | parallel_backend_unavailable |
