# Optimization On/Off Equivalence Protocol

Round 47 compares all safe optimization flags off against selected safe flags on.

## Default Test Case

```text
Nx = Ny = 4
num_steps = 3
tolerance = 1e-12
```

## Formal Artifact Case

```text
Nx = Ny = 8
num_steps = 4
tolerance = 1e-12
```

## Metrics

- `q_l2`
- `v_l2`
- `combined_qv_l2`
- `p_zero_mean_l2`

Pressure is diagnostic-only and is excluded from the primary q/v combined norm.

## Pass Criteria

```text
q_l2 <= 1e-12
v_l2 <= 1e-12
combined_qv_l2 <= 1e-12
```
