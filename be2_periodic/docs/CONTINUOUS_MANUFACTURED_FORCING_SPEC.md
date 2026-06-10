# Continuous Manufactured Forcing Spec

Round 26 introduces a continuous-time manufactured forcing smoke experiment.
Unlike Round 25, the forcing is not defined as the discrete residual at the
exact state.  Instead, the exact smooth fields define continuous-time forcing
sampled at the midpoint of each time step.

## Default Model

The first model is:

```text
continuous_forced_model = "velocity_pressure_only"
```

It is a simplified experiment-only model designed to isolate velocity time
discretization and pressure correction.  It does not verify the full BE2
closure/mobility/chemistry coupling.

The velocity forcing is constructed from

```text
rho_s v_t + rho_s (v . grad) v = -grad(p)
    + eta div(kappa(v)+kappa(v)^T) + f_v.
```

Therefore

```text
f_v = rho_s v_t
    + rho_s (v . grad) v
    + grad(p)
    - eta div(kappa(v)+kappa(v)^T).
```

For Q, the simplified experiment uses

```text
q_t = f_Q.
```

This keeps Q admissibility and q-error diagnostics in the experiment while the
main purpose remains velocity/pressure time discretization.

