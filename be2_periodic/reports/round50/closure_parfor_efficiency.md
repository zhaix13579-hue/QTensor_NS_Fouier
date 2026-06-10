# Round 50 closure parfor 效率对比

All runtime comparisons are bounded MATLAB benchmark results, not production-scale performance guarantees.

| optimization_case | grid | repeat_count | pass_rate | runtime_before | runtime_after | speedup_mean | recommendation | reason |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| closure_parfor_workers_2 | 8 | 1 | 1 | 0.4023470833333334 | 0.8433825416666667 | 0.4770635665972257 | keep_experimental | parallel_pool_available |
| closure_parfor_workers_2 | 16 | 1 | 1 | 0.4992827916666667 | 0.822139 | 0.607297296037126 | keep_experimental | parallel_pool_available |
