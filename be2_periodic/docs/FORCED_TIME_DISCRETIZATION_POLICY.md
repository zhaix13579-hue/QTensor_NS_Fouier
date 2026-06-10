# Forced Time Discretization Policy

Continuous manufactured forcing is inserted with midpoint time sampling:

```text
t_mid = t_n + dt/2
R_Q_forced = R_Q_simplified - dt * f_Q(t_mid)
R_v_forced = R_v_simplified - dt * f_v(t_mid)
```

The simplified velocity residual is

```text
rho_s (v_tilde^{n+1} - v^n)
+ dt * rho_s * vbar^{n+1/2} . grad((v_tilde^{n+1}+v^n)/2)
+ dt * grad(p^n)
- dt * eta * div(sym kappa((v_tilde^{n+1}+v^n)/2))
- dt * f_v(t_mid).
```

After the nonlinear smoke solve, the existing second-order pressure projection
is applied.  Pressure is reported with gauge removed and remains diagnostic,
not part of the primary q/v norm.

This policy is experiment-only and does not modify production residuals or JVPs.

