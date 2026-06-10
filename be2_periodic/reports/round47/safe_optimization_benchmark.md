# Round 47 Safe Optimization Benchmark

- `conclusion`: safe_prototype_equivalent_runtime_measured
- `production_validated`: 0
- `pressure_diagnostic_only`: 1

| case | success | equivalent | runtime_total | runtime_per_step | speedup_vs_baseline |
| --- | --- | --- | --- | --- | --- |
| baseline | 1 | 1 | 36.267227 | 6.044537833333333 | 1 |
| constant_spectral_cache_on | 1 | 1 | 34.461258375 | 5.7435430625 | 1.052405765493176 |
| shape_buffers_on | 1 | 1 | 34.47971658333334 | 5.746619430555556 | 1.051842375570184 |
| batch_export_on | 1 | 1 | 34.39487433333333 | 5.732479055555555 | 1.054436967802848 |
| all_safe_flags_on | 1 | 1 | 34.32850591666666 | 5.721417652777777 | 1.056475545077308 |
