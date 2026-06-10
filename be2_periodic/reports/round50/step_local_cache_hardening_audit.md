# Round 50 step-local cache 加固审计

本审计只检查缓存依赖和失效机制，不改变数值公式。

- `cache_valid_initial`: 1
- `cache_reuse_same_dependency`: 1
- `qbar_cached_error`: 0
- `qbar_cached_correct`: 1
- `closure_blocks_cached`: 1
- `residual_context_cached`: 1
- `qbar_derivatives_cached`: 1
- `old_state_derivatives_cached`: 1
- `dependency_hash_exists`: 1
- `invalidate_on_qbar_change`: 1
- `invalidate_on_dt_change`: 1
- `invalidate_on_param_change`: 1
- `invalidate_on_grid_change`: 1
- `invalidate_on_step_change`: 1
- `no_line_search_stale_cache`: 1
- `no_newton_stale_cache`: 1
- `success`: 1
- `reason`: step_local_cache_hardened
- `conclusion`: step_local_cache_hardened
- `pressure_diagnostic_only`: 1
- `production_validated`: 0
