# Round 50 选择性性能 profile

本轮不推荐 `all_safe_flags_on`，只推荐通过等价性和 bounded benchmark 的 opt-in profile。

- `profile.name`: step_local_cache_only
- `profile.flags`: step_local_closure_cache+step_local_derivative_cache
- `profile.is_default`: 0
- `profile.is_opt_in`: 1
- `profile.reason`: step_local_cache_stable_speedup_closure_parfor_experimental
- `production_validated`: false
- `pressure_diagnostic_only`: true
