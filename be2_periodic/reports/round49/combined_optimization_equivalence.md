# Round 49 Combined Optimization Equivalence

Pressure is diagnostic-only. Production validated is false.

- `reason`: round49_optimizations_equivalent
- `production_validated`: false
- `pressure_diagnostic_only`: true

| case | enabled_flags | success | equivalent | q_l2 | v_l2 | combined_qv_l2 | p_zero_mean_l2 | jvp_rel_error | closure_rel_error | reason |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| baseline | none | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | completed |
| closure_parfor_only | closure_parfor | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | completed |
| step_local_cache_only | step_local_closure_cache+step_local_derivative_cache | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | completed |
| newton_local_jvp_cache_only | newton_local_jvp_cache | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | completed |
| pointwise_block_jvp_only | pointwise_tensor_block_jvp | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | completed |
| gmres_shape_buffers_only | gmres_shape_buffers | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | completed |
| combined_safe_flags | closure_parfor+step_local_closure_cache+step_local_derivative_cache+newton_local_jvp_cache+pointwise_tensor_block_jvp+gmres_shape_buffers | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | completed |
