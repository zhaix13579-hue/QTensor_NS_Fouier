# Round 50 closure parfor 真实 benchmark

本 benchmark 会尝试使用真实 parallel pool；如果 pool 不可用，报告 legal reason。

- `recommendation`: keep_experimental
- `reason`: parallel_pool_available
- `production_validated`: false

| grid | workers | pool | serial | parfor excl pool | speedup excl pool | rel_error | pass | recommendation |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | --- | --- |
| 8 | 2 | 1 | 0.4023470833333334 | 0.8433825416666667 | 0.4770635665972257 | 0 | 1 | long_run_only_or_experimental |
| 16 | 2 | 1 | 0.4992827916666667 | 0.822139 | 0.607297296037126 | 0 | 1 | long_run_only_or_experimental |
