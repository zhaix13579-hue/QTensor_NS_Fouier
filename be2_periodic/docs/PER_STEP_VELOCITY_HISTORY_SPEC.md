# Per-Step Velocity History Spec

Round 22 records lightweight per-step velocity diagnostics in the short Newton
smoke trajectory helper. It does not store full trajectories, closure blocks, or
large arrays.

## Interface

```matlab
hist = BE2_per_step_velocity_history(run_output, ops, params, opts)
```

The input is the output of `BE2_run_short_newton_smoke_trajectory` or a report
containing `run_outputs`.

## Fields

The extracted history contains:

- `step`
- `t`
- `vtilde_norm`
- `vprojected_norm`
- `projection_correction_norm`
- `div_vtilde`
- `div_vprojected`
- `pressure_mean`
- `q_margin`
- `residual_reduction_ratio`
- `has_heavy_closure_blocks`

The expected diagnostic pattern is:

```text
div_vprojected << div_vtilde
q_margin > 0
```

No pressure projection is moved into the nonlinear residual or Newton smoke
solve. The projection remains a post-solve smoke-step diagnostic.
