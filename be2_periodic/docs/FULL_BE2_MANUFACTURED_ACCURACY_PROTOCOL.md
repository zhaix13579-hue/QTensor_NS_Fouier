# Full BE2 Manufactured Accuracy Protocol

The Round 30 accuracy protocol uses small periodic grids and short time
windows.  Default settings are:

```text
Nx = Ny = 4
T = 2e-3
dt_list = [1e-3, 5e-4, 2.5e-4]
manufactured_q_amplitude = 1e-3
startup_mode = exact_history
```

For each `dt`, the experiment builds exact manufactured history at
`t0-dt` and `t0`, advances with the full continuous-forced residual, applies
the existing second-order pressure projection, and compares the final state
against the exact manufactured fields.

Primary accuracy quantities are:

```text
q_l2
v_l2
vtilde_l2
combined_qv_l2
```

Pressure diagnostics are reported separately:

```text
p_zero_mean_l2
gradp_l2
```

The protocol is a smoke-quality manufactured solve.  It can show promising
time-error trends, but it is not a production-grade validation.
