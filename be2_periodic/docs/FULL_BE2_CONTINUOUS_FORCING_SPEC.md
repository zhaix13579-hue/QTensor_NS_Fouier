# Full BE2 Continuous Forcing Spec

Round 27 adds an exact-state truncation residual scaling audit for full BE2
continuous forcing.  It does not solve the forced full BE2 system.

The forcing is not defined as the discrete residual at the exact state.  Instead
the exact Q/v/p fields are inserted into the continuous-time limit implied by
the existing periodic BE2 residual formulas.  The discrete residual is then
forced by midpoint sampling:

```text
R_Q_forced = R_Q_unforced - dt * f_Q(t_mid)
R_v_forced = R_v_unforced - dt * f_v(t_mid)
t_mid = t_n + dt/2
```

The exact manufactured state should then have a truncation residual of order
`O(dt^3)` for the unscaled residual and `O(dt^2)` for residual divided by `dt`,
up to smoke-size grid effects and implementation limitations.

