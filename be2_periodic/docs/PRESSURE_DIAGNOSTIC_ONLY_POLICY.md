# Pressure Diagnostic-Only Policy

Round 33 does not require pressure to be second order.

The full-parameter startup step keeps the first-order pressure projection:

```text
Delta phi = rho_s/dt * div(v_tilde_new)
v_new = v_tilde_new - dt/rho_s * grad(phi)
p_new = p_old + phi
```

This is intentionally distinct from the second-order pressure update
`p_old + 2*phi`.

Pressure diagnostics reported by Round 33 experiments:

```text
p_zero_mean_l2
gradp_l2
```

These diagnostics do not enter:

```text
combined_qv_l2
```
