# Round 45 Fine Hotspot Report

Pressure is diagnostic-only.

- `conclusion`: fine_profile_indicates_jvp_gmres_hotspot
- `hotspot_rank`: analytic_jvp_apply, gmres_operator_calls, residual_evaluation, closure_pointwise_bfgs, closure_block_assembly, export, diagnostics, projection, unknown_inner_solver

| stage | total_time | fraction | call_count | mean_time | max_time | notes |
| --- | --- | --- | --- | --- | --- | --- |
| analytic_jvp_apply | 15.285207625 | 0.4656356897520834 | 65 | 0.2351570403846154 | 0.29285925 | passive nested timing |
| gmres_operator_calls | 15.285207625 | 0.4656356897520834 | 65 | 0.2351570403846154 | 0.29285925 | operator apply timing; final residual check may be included |
| residual_evaluation | 12.670934625 | 0.3859966791857974 | 55 | 0.2303806295454545 | 0.2811189166666667 | passive nested timing |
| closure_pointwise_bfgs | 12.25496308333333 | 0.3733248725297726 | 34816 | 0.0003519922760608149 | 0.05734029166666667 | passive nested timing |
| closure_block_assembly | 8.040337625000026 | 0.2449340727130957 | 34816 | 0.0002309380062327673 | 0.02517116666666667 | passive nested timing |
| projection | 0.003314458333333333 | 0.0001009688667671079 | 5 | 0.0006628916666666666 | 0.0009177499999999999 | passive nested timing |
| export | 0.020189625 | 0.0006150397294790365 | 1 | 0.020189625 | 0.020189625 | passive nested timing |
| diagnostics | 0.003641375 | 0.0001109277807255819 | 6 | 0.0006068958333333333 | 0.001154916666666667 | passive nested timing |
| unknown_inner_solver | 0 | 0 | 0 | 0 | 0 | remaining or unseparated inner solver work |
