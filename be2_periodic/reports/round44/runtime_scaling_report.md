# Round 44 Runtime Scaling Report

Pressure is diagnostic-only.

This is bounded runtime evidence, not benchmark-stable production scaling.

- `conclusion`: runtime_scaling_indicates_gmres_hotspot
- `grid_levels`: [8 16 32]
- `runtime_per_step`: [1.4401399 4.8960529 18.326583]
- `runtime_ratio`: [1 3.3997066 12.725558]
- `hotspot_rank`: gmres_iterations, closure_pointwise_calls, grid_runtime_growth

| case_name | grid | runtime_per_step | max_gmres | max_closure_iter |
| --- | --- | --- | --- | --- |
| round42_extended_bounded_long | 8 | 1.440139856770833 | 9 | 9 |
| round43_n16_bounded_long | 16 | 5.470984231770833 | 11 | 9 |
| round42_n32_archive_case | 32 | 16.21887254166667 | 16 | 8 |
| round43_n32_capped_extended | 32 | 18.69649926041667 | 16 | 8 |
| round44_profiled_n16_case | 16 | 4.321121635416667 | 11 | 8 |
| round44_n32_resumable_long | 32 | 20.06437605902778 | 16 | 8 |
