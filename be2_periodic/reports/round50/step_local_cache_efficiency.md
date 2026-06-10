# Round 50 step-local cache 效率对比

All runtime comparisons are bounded MATLAB benchmark results, not production-scale performance guarantees.

| optimization_case | grid | repeat_count | pass_rate | runtime_before | runtime_after | speedup_mean | recommendation | reason |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| step_local_cache_only | 8 | 1 | 1 | 7.224388625 | 2.199449375 | 3.284635103274427 | recommend_opt_in | step_local_cache_bounded_benchmark |
| step_local_cache_only | 16 | 1 | 1 | 16.35442579166667 | 2.427645625 | 6.736743461750794 | recommend_opt_in | step_local_cache_bounded_benchmark |
