# Startup To Second-Order History Policy

The full-parameter first-order startup consumes exactly one time step:

```text
(q^0, v^0, p^0) -> (q^1, v^1, p^1)
```

The returned second-order history is:

```text
q_prev = q^0
q_cur  = q^1
v_prev = v^0
v_cur  = v^1
p_cur  = p^1
t_cur  = t0 + dt
step   = 1
```

The adapter is:

```text
BE2_make_history_from_full_parameter_startup
```

It is a thin startup-only helper.  It does not run multiple time steps, write a
trajectory, or promote the smoke stack to production status.
