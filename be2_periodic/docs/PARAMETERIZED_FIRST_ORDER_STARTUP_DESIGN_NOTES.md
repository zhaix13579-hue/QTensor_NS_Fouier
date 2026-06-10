# Parameterized First-Order Startup Design Notes

Round 32 did not implement a parameterized startup.  It only diagnosed whether
the normalized FFT startup was consistent enough for the full BE2 smoke
parameters.

Round 33 implements the separate startup policy:

```text
full_parameter_first_order_startup
```

It is implemented through:

```text
BE2_residual_step1_full_parameter_periodic
BE2_jvp_step1_full_parameter_periodic
BE2_step1_full_parameter_startup_periodic
```

The existing `fft_first_order_startup` policy is retained as the Round 28
normalized C++ startup baseline.

The full-parameter first-order startup:

- derive the step-1 residual from the same full BE2 parameter convention used
  by the second-order residual;
- keep first-order pressure projection as `p_new = p_old + phi`;
- keep the startup closure policy local to the startup step;
- provide an analytic startup JVP for the parameterized residual;
- remain separate from second-order residual/JVP formulas.

## Coefficient Policy

```text
Q equation:
  - c*dt * kappa(v_tilde_new)^T N_old

Momentum equation:
  - c*dt * div(N_old mu_plus(q_new))
  + c*dt * div(N_old mu_minus(q_old))
  - c*zeta*I22*dt/m0 * div(kappa(v_tilde_new)^T M4_old)
```

When `c=zeta=I22=m0=1`, the full-parameter startup residual reduces to the
Round 28 normalized FFT startup residual.
