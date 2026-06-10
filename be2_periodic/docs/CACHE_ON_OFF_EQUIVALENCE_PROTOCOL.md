# Cache On/Off Equivalence Protocol

Round 46 cache equivalence compares the default path with the safe-cache path.

## Default Case

```text
Nx = Ny = 4
num_steps = 3
initial_case = case_03_mixed_qv_smooth
tolerance = 1e-12
```

## Comparison Metrics

- `q_l2`
- `v_l2`
- `combined_qv_l2`
- `p_zero_mean_l2`

Pressure remains diagnostic-only and is not part of the primary q/v combined norm.

## Pass Criteria

```text
q_l2 <= 1e-12
v_l2 <= 1e-12
combined_qv_l2 <= 1e-12
```

The cache/preallocation prototype remains default-off even when this equivalence passes.
