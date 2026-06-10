# Round 51 pointwise JVP 效率

All runtime comparisons are bounded MATLAB benchmark results, not production-scale performance guarantees.

| case | grid | workers | before | after | speedup | pass | recommendation | reason |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| expanded_pointwise_jvp_local_apply | 8 | 0 | 0.1412879305555556 | 0.1359425694444444 | 1.039320730312484 | 1 | safe_partial_pointwise_subpath | partial_full_path_timing_not_production_speedup |
