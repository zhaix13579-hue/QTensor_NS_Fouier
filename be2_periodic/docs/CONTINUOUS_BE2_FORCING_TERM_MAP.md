# Continuous BE2 Forcing Term Map

The forcing signs are derived from the existing production residual as
`dt -> 0`.

## Q Equation

The Q residual limit is:

```text
R_Q/dt -> q_t
        + v . grad(q)
        + M(q) mu_plus(q)
        - M(q) mu_minus(q)
        - c kappa(v)^T . N(q)
```

The full continuous Q forcing is therefore:

```text
f_Q = q_t
    + v . grad(q)
    + M(q) mu_plus(q)
    - M(q) mu_minus(q)
    - c kappaTN(q,v)
```

## Momentum Equation

The temporary-velocity momentum residual limit is:

```text
R_v/dt -> rho_s v_t
        + rho_s v . grad(v)
        + grad(p)
        - c div(N mu_plus)
        + c div(N mu_minus)
        - 2 eta div(kappa+kappa^T)
        - c zeta I22/m0 div(kappa^T M4)
        - grad(Q) . mu_plus
        + grad(Q) . mu_minus
```

The factor `2 eta` comes from the existing residual containing one viscous term
on each side of the midpoint split.

