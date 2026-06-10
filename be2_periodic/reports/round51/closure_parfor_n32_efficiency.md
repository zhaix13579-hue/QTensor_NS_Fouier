# Round 51 closure parfor n≈32 效率

All runtime comparisons are bounded MATLAB benchmark results, not production-scale performance guarantees.

| case | grid | workers | before | after | speedup | pass | recommendation | reason |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| closure_parfor | 16 | 2 | 1.047630833333333 | 1.568842916666666 | 0.6677729313775043 | 1 | recommend_for_medium_large_opt_in | parfor_backend_completed |
| closure_parfor | 16 | 4 | 0.5230629583333334 | 2.462313416666667 | 0.2124274492405702 | 1 | recommend_for_medium_large_opt_in | parfor_backend_completed |
| closure_parfor | 32 | 2 | 1.749324916666667 | 1.06992125 | 1.635003432885053 | 1 | recommend_for_medium_large_opt_in | parfor_backend_completed |
| closure_parfor | 32 | 4 | 1.797853 | 1.450454916666667 | 1.239509742317051 | 1 | recommend_for_medium_large_opt_in | parfor_backend_completed |
