# Full BE2 Truncation Residual Scaling Spec

The audit evaluates exact manufactured states:

```text
q_prev = q(t_n-dt), q_cur = q(t_n), q_new = q(t_n+dt)
v_prev = v(t_n-dt), v_cur = v(t_n)
p_cur = p(t_n)
v_tilde_new = v(t_n+dt)
    + dt/(2*rho_s) * grad(p(t_n+dt)-p(t_n))
```

For each `dt`, the audit records:

- Q-only forced residual norm,
- momentum-only forced residual norm,
- coupled forced residual norm,
- each norm divided by `dt`,
- q admissibility and qbar projection count,
- exact/projected divergence checks,
- continuous forcing term diagnostics.

The audit reports observed orders for both residual and residual divided by
`dt`.  It does not require perfect order 3 in this first full-BE2 forcing pass,
but non-finite values or qbar projection in the interior smooth case fail.

