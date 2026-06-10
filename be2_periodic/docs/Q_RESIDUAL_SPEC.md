# Q Residual Spec

This document covers only the periodic second-order Q-equation residual.
It does not define a momentum residual, coupled residual, time stepper,
Newton-GMRES solve, or JVP.

## Shapes

Round 04 continues the project-wide shape conventions:

- scalar field: `Ny x Nx`
- q-field: `Ny x Nx x 5`
- v-field: `Ny x Nx x 3`
- q-only packed vector: grid-major interleaved five-component order
- full state: `[q1,q2,q3,q4,q5,v1,v2,v3]` interleaved

## Extrapolated Data

```matlab
qbar_raw = 1.5*q_cur - 0.5*q_prev
vbar     = 1.5*v_cur - 0.5*v_prev
```

`BE2_compute_qbar` and `BE2_compute_vbar` do not project or otherwise
modify these extrapolated fields.

## Context

```matlab
ctx = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_cur, v_prev, ops, params, opts)
```

The context stores:

- `ctx.qbar_raw`
- `ctx.vbar`
- `ctx.v_cur`
- `ctx.closure`
- `ctx.qbar_proj`
- `ctx.proj_info`
- `ctx.mu_minus_bar`
- `ctx.grad_qbar`
- `ctx.context_info`

By default, `grad_qbar` and `mu_minus_bar` are evaluated from `qbar_raw`.
The closure/mobility blocks are evaluated from `qbar_proj`, where
`qbar_proj` is produced by `BE2_project_Qfield_qepsilon`.  The raw qbar is
not overwritten.

`opts.use_projected_qbar_everywhere` exists as an explicit policy override
and defaults to `false`.

## Local Terms

Advection:

```matlab
adv_q_j = v1*dx(q_j) + v2*dy(q_j), j=1,...,5
```

Kappa:

```text
kappa_{i1} = dx(v_i)
kappa_{i2} = dy(v_i)
kappa_{i3} = 0
```

The `kappa^T*N` projection is implemented in
`BE2_kappaTN_projection_periodic` by migrating
`matlab/computeKappaTNProjection_legendre.m` from LGL derivatives to
periodic Fourier derivatives.  `closure.N` is the old `m4P` block.

## Q Residual Interface

```matlab
[RQ, terms] = BE2_residual_Q_second_order_periodic(q_new, v_tilde_new, q_cur, ctx, ops, params, opts)
```

`terms` is optional and is intended for local testing and diagnostics.

## Q Residual Formula

```text
R_Q =
q_new
+ dt/2 * [v_tilde_new · grad(qbar_raw)]
+ dt   * [Mbar * Iplus(q_new,q_cur)]
- c*dt/2 * [kappa(v_tilde_new)^T · Nbar]
-
{
q_cur
- dt/2 * [v_cur · grad(qbar_raw)]
+ dt   * [Mbar * mu_minus(qbar_raw)]
+ c*dt/2 * [kappa(v_cur)^T · Nbar]
}
```

Here:

- `Iplus(q_new,q_cur)` is `BE2_Iplus_radau_periodic`.
- `mu_minus(qbar_raw)` is `BE2_mu_minus` under the default policy.
- `Mbar` and `Nbar` come from `ctx.closure`, built from projected qbar.
- `dt = params.dt`.
- `c = params.c`.
