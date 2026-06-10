# Momentum Residual Spec

Round 05 implements only the periodic second-order momentum residual and
its local Fourier terms.  It does not implement a coupled residual, a
second-order stepper, Newton-GMRES, a JVP solver, operator splitting, or a
pressure projection.

## Shape Convention

The project-wide Round 03 convention is used without changes:

- scalar field: `Ny x Nx`
- q-field: `Ny x Nx x 5`
- v-field: `Ny x Nx x 3`
- packed q-only vector: grid-major interleaved five-component order handled
  by `BE2_pack_qfield` / `BE2_unpack_qfield`
- full state: `[q1,q2,q3,q4,q5,v1,v2,v3]` interleaved

All local terms in this spec use Fourier derivatives from
`BE2_periodic_derivatives`.

## Local Terms

`BE2_advect_vfield_periodic(v_adv, v_target, ops)` computes

```text
adv_v_i = v_adv1 * dx(v_target_i) + v_adv2 * dy(v_target_i), i=1,2,3.
```

The third velocity component is transported, but it is not an advecting
spatial velocity.

`BE2_pressure_gradient_periodic(p, ops)` returns

```text
gradp(:,:,1) = dx(p)
gradp(:,:,2) = dy(p)
gradp(:,:,3) = 0.
```

`BE2_div_sym_kappa_periodic(v, ops)` uses the Round 04 convention
`kappa_{i1}=dx(v_i)`, `kappa_{i2}=dy(v_i)`, `kappa_{i3}=0` and computes

```text
div_1 = dx(2*dx(v1)) + dy(dy(v1)+dx(v2))
div_2 = dx(dy(v1)+dx(v2)) + dy(2*dy(v2))
div_3 = lap(v3).
```

`BE2_div_N_mu_periodic(closure, mu, ops, params, opts)` computes
`div(Nbar · mu)` using `closure.N` and the frozen projected field
`closure.qbar_proj`.  The coefficient expansion is migrated from
`matlab/computeDivNMuS_legendre.m`.

`BE2_div_kappaM4_periodic(v, closure, ops, params, opts)` computes
`div(kappa(v)^T · M4bar)` using `closure.M4` and `closure.qbar_proj`.  The
coefficient expansion is migrated from `matlab/computeDivKappaM4_legendre.m`.

`BE2_gradQ_dot_mu_periodic(q, mu, ops, params, opts)` computes

```text
(grad(Q) · mu)_i = sum_alpha Lambda_alpha * partial_i(q_alpha) * mu_alpha
Lambda = [2/3, 2, 1/2, 1/2, 1/2].
```

The third component is zero.  The weights are the Frobenius weights induced
by the five-component symmetric traceless Q basis, not an unweighted
Euclidean dot product.

## Residual Interface

The fixed interface is:

```matlab
[Rv, terms] = BE2_residual_momentum_second_order_periodic( ...
    v_tilde_new, q_new, p_cur, v_cur, q_cur, ctx, ops, params, opts)
```

where `ctx` is built by `BE2_make_Q_residual_context_periodic` and supplies:

- `ctx.vbar`
- `ctx.qbar_raw`
- `ctx.closure`
- `ctx.mu_minus_bar`

The residual is

```text
R_v =
rho_s * v_tilde_new
+ rho_s*dt/2 * [bar_v · grad(v_tilde_new)]
- c*dt * div(Nbar · Iplus(q_new,q_cur))
- eta*dt * div(kappa(v_tilde_new)+kappa(v_tilde_new)^T)
- c*zeta*I22*dt/(2*m0) * div(kappa(v_tilde_new)^T · M4bar)
- dt * [grad(qbar_raw) · Iplus(q_new,q_cur)]
-
{
rho_s * v_cur
- rho_s*dt/2 * [bar_v · grad(v_cur)]
- dt * grad(p_cur)
- c*dt * div(Nbar · mu_minus(qbar_raw))
+ eta*dt * div(kappa(v_cur)+kappa(v_cur)^T)
+ c*zeta*I22*dt/(2*m0) * div(kappa(v_cur)^T · M4bar)
- dt * [grad(qbar_raw) · mu_minus(qbar_raw)]
}.
```

`Iplus(q_new,q_cur)` is computed by `BE2_Iplus_radau_periodic`; `mu_minus`
is taken from `ctx.mu_minus_bar`.  `closure.N` and `closure.M4` are based on
the projected `ctx.qbar_proj`, while transport and `grad(Q)·mu` use the raw
`ctx.qbar_raw` policy from the context.
