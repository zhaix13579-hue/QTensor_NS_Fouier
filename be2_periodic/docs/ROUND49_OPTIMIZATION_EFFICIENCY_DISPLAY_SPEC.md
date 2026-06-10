# Round 49 Optimization Efficiency Display Spec

`BE2_make_round49_optimization_efficiency_display` exports:

- `reports/round49/optimization_efficiency_display.md`
- `reports/round49/optimization_efficiency_display.csv`
- `reports/round49/optimization_efficiency_display.tex`

The display compares baseline before times with each opt-in case after times.
Columns include total runtime, runtime per step, closure time, JVP time, GMRES
time, residual time, speedup, memory estimate, recommendation, and reason.

Required note:

```text
All runtime comparisons are MATLAB bounded benchmark results, not production-scale performance guarantees.
```

Recommendations are limited to:

- `recommend_next_round`
- `keep_experimental`
- `disabled_not_equivalent`
- `parallel_backend_unavailable`
- `no_speedup`
- `inconclusive`
