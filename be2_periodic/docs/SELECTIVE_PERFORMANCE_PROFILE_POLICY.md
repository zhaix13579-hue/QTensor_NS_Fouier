# 选择性性能 profile 策略

Round 50 不推荐 `all_safe_flags_on`。只有同时满足等价性和 bounded benchmark
正收益的优化，才能进入推荐 profile。

允许的 profile 名称：

- `step_local_cache_only`
- `step_local_cache_plus_closure_parfor`
- `step_local_cache_plus_batch_export`
- `experimental_all_flags`

默认策略：

- 如果 step-local cache 跨网格等价且稳定加速，推荐
  `step_local_cache_only`；
- 只有真实 parfor benchmark 等价且 excluding pool startup 加速时，
  才额外推荐 `closure_parfor`；
- Newton-local cache、pointwise block JVP、GMRES shape buffers 和 combined all
  flags 在本轮保持 experimental。

profile 只能 opt-in，不能默认开启。`production_validated` 保持 false。
