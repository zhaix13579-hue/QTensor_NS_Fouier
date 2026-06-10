# Round 50 选择性 profile 效率结论

All runtime comparisons are bounded MATLAB benchmark results, not production-scale performance guarantees.

- `profile_name`: step_local_cache_only
- `profile_flags`: step_local_closure_cache+step_local_derivative_cache
- `is_default`: 0
- `is_opt_in`: 1
- `step_cache_speedup_mean`: 5.010689282512611
- `step_cache_equivalence_pass_rate`: 1
- `closure_parfor_recommendation`: keep_experimental
- `production_validated`: false
- `pressure_diagnostic_only`: true
