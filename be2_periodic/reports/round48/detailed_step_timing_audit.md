# Round 48 Detailed Step Timing Audit

Profiling is passive and diagnostic only.

| field | value | field_status |
| --- | --- | --- |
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

## Hotspot Rank

- analytic_jvp_apply
- gmres_operator_calls
- residual_evaluation
- closure_pointwise_bfgs
- closure_block_assembly
- diagnostics
- projection
- unknown_inner_solver
