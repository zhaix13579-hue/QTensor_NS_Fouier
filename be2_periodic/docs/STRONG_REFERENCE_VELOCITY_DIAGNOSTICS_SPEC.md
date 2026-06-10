# Strong Reference Velocity Diagnostics Spec

Round 22 adds a smoke-sized reference-strength diagnostic for the periodic
second-order Newton smoke experiment.

## Interface

```matlab
report = BE2_stronger_reference_velocity_experiment(opts)
```

The helper compares:

```text
dt_ref = min(dt_list)/2
dt_ref = min(dt_list)/4
dt_ref = min(dt_list)/8
```

Default settings remain small:

```text
Nx = Ny = 4
T = 1e-5
dt_list = [1e-5, 5e-6, 2.5e-6]
```

The shorter default keeps the `/8` reference check smoke-sized. This is not a
production accuracy experiment.

## Output

The report includes:

- `dt_list`
- `T`
- `dt_ref_list`
- `v_orders_by_reference`
- `q_orders_by_reference`
- `v_order_last_by_reference`
- `q_order_last_by_reference`
- `v_order_variation`
- `q_order_variation`
- `v_machine_precision_plateau`
- `q_machine_precision_plateau`
- `reference_quality_conclusion`

Allowed reference conclusions:

- `reference_still_too_weak`
- `reference_sufficient_for_smoke`
- `non_informative_machine_precision`
- `unresolved`

If velocity order continues to change materially as `dt_ref` is refined, the
reference is considered too weak for a velocity-order conclusion.
