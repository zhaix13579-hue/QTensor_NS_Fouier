# closure parfor worker 与 pool policy

Round 51 中，closure parfor 使用显式 pool policy。

默认：

```matlab
use_closure_parfor = false
closure_parallel_backend = "serial"
closure_parfor_start_pool_if_missing = false
```

正式 benchmark 可以显式设置：

```matlab
use_closure_parfor = true
closure_parallel_backend = "parfor"
closure_parfor_start_pool_if_missing = true
```

要求：

- 无 pool 时不能静默声称 parfor benchmark 完成。
- 必须记录 requested worker count 与 actual worker count。
- 必须分别报告 including pool startup 和 excluding pool startup。
- worker 数不匹配时必须在 reason 中体现。
