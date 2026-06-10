# Round 53 Closure Block Pointwise Apply Efficiency

This is a small deterministic analytic-JVP display, not a broad benchmark matrix.

- closure_block_apply_success: 1
- closure_block_max_rel_error_vs_tiny_sparse_debug: 0
- jvp_rel_error: 0
- jvp_time_legacy: 0.4494195416666666
- jvp_time_pointwise: 0.636115125
- speedup: 0.7065066117814235
- uses_global_sparse_production: 0
- uses_finite_difference_jvp: 0
- Q4_available: 1
- Q4_source: closure.Q4

Production JVP remains matrix-free: FFT/spectral derivative vectors are computed first, then local closure objects are applied as pointwise blocks/tensors.
