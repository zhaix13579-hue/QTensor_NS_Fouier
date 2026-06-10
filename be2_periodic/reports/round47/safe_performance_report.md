# Round 47 Safe Performance Report

The periodic BE2 solver is a medium-grid-bounded, resumable, passively-profiled, safe-performance-prototype-equipped production-candidate workflow.

It is not fully production-validated.

Pressure is diagnostic-only.

- `optimization_equivalence`: safe_optimization_on_off_equivalent
- `benchmark_conclusion`: safe_prototype_equivalent_runtime_measured
- `jvp_split_completeness`: partial
- `production_validated`: false
- `pressure_diagnostic_only`: true

## Default-Off Flags

- `use_safe_performance_prototype`
- `use_constant_spectral_cache`
- `use_shape_only_buffers`
- `use_batch_export`
- `profile_jvp_component_terms`
