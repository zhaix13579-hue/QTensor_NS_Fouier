# Full-Parameter First-Order Startup Spec

Round 33 adds the startup policy:

```text
full_parameter_first_order_startup
```

This policy is only for the step-1 history required by the second-order BE2
smoke stack.  It is not a production trajectory runner, not a production
second-order stepper, and not a production Newton-GMRES solver.

## Files

```text
src/startup/BE2_residual_step1_full_parameter_periodic.m
src/startup/BE2_jvp_step1_full_parameter_periodic.m
src/startup/BE2_step1_full_parameter_startup_periodic.m
src/startup/BE2_make_history_from_full_parameter_startup.m
```

## Residual Scope

The unknown is:

```text
U_new = [q_new, v_tilde_new]
```

The old state, pressure, and closure are fixed:

```text
q_old, v_old, p_old, closure_old
```

The closure is built from `q_old`.  The residual uses the full BE2 parameter
convention:

```text
c, zeta, I22, m0, eta, rho_s
```

The startup residual can optionally subtract an experiment-only
`opts.step1_forcing` with fields `f_Q` and `f_v`.  This is used by the
full continuous-forced manufactured L2 audit.

## Coefficients

The Q equation includes:

```text
- c*dt * kappa(v_tilde_new)^T N_old
```

The momentum equation includes:

```text
- c*dt * div(N_old mu_plus(q_new))
+ c*dt * div(N_old mu_minus(q_old))
- c*zeta*I22*dt/m0 * div(kappa(v_tilde_new)^T M4_old)
```

When `c=zeta=I22=m0=1`, this reduces to the Round 28 normalized FFT startup
residual.
