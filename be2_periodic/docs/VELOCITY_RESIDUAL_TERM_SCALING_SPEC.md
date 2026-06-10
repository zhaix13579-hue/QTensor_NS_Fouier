# Velocity Residual Term Scaling Spec

Round 22 adds a read-only diagnostic for the relative size of momentum residual
terms across time steps.

## Interface

```matlab
scal = BE2_velocity_residual_term_scaling(report_or_runs, ops, params, opts)
```

The function reads per-step term norms when present. If they are not available,
it runs a small smoke convergence report with `collect_velocity_term_history`
enabled.

## Recorded Terms

The diagnostic records:

- `rho_v_term_norm`
- `adv_v_term_norm`
- `divN_Iplus_norm`
- `viscous_term_norm`
- `divKM4_term_norm`
- `gradQ_Iplus_norm`
- `pressure_grad_norm`
- `projection_correction_norm`
- `velocity_residual_norm`

For each term it also reports adjacent time-step ratios. These are diagnostics
only; no residual formula, JVP formula, GMRES operator, stepper, or projection
formula is changed.

## Interpretation

The diagnostic is intended to flag whether pressure-gradient or projection
correction scales dominate the velocity update, or whether a residual-equation
term deserves deeper inspection in a later round.
