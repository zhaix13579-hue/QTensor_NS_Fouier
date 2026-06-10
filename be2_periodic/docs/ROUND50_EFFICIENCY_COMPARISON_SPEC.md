# Round 50 效率对比展示规范

`BE2_round50_efficiency_comparison` 导出：

- `reports/round50/step_local_cache_efficiency.csv`
- `reports/round50/step_local_cache_efficiency.md`
- `reports/round50/closure_parfor_efficiency.csv`
- `reports/round50/closure_parfor_efficiency.md`
- `reports/round50/selective_profile_efficiency.md`
- `reports/round50/round50_efficiency_summary.tex`

展示内容比较：

- step-local cache benchmark matrix 的 before/after runtime；
- real closure parfor benchmark 的 serial/parfor runtime；
- selected opt-in profile 的推荐原因。

必须包含声明：

```text
All runtime comparisons are bounded MATLAB benchmark results, not production-scale performance guarantees.
```

pressure 仍然只作为 diagnostic-only 量，不进入 primary q/v combined norm。
