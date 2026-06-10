# Coupled JVP Spec

Round 10 adds the first analytic frozen-context JVP for the periodic
second-order coupled residual.  It does not add a Newton-GMRES driver and
does not use numerical differencing in production JVP code.

## Frozen-Context Assumption

The JVP computes

```text
J(U_base)[dU],  U = [q_new, v_tilde_new].
```

The following data are fixed:

- `q_cur`, `q_prev`
- `v_cur`, `v_prev`
- `p_cur`
- `ctx = BE2_make_Q_residual_context_periodic(...)`
- closure, `qbar_raw`, `vbar`, `mu_minus_bar`

Only `q_new` and `v_tilde_new` are differentiated.  This is the JVP needed
for a nonlinear solve of the current time-step unknowns with frozen history
and closure context.

## Iplus JVP

`BE2_jvp_Iplus_periodic(q_new, q_cur, dq_new, ops, params, opts)` evaluates

```text
D Iplus[dq_new] = sum_r w_r*s_r*Dmu_plus(q_stage_r)[dq_new]
q_stage_r = s_r*q_new + (1-s_r)*q_cur.
```

It delegates to the Round 02 analytic Radau JVP and `BE2_Dmu_plus_jvp`.

## Q Residual JVP

For frozen context:

```text
D R_Q[dq,dv] =
dq
+ dt/2 * adv(dv, qbar_raw)
+ dt * Mbar * DIplus[dq]
- c*dt/2 * KN(dv).
```

`KN(dv)` is valid because the kappa-T-N projection is linear in velocity when
closure is frozen.

## Momentum Residual JVP

For frozen context:

```text
D R_v[dq,dv] =
rho_s * dv
+ rho_s*dt/2 * adv(vbar, dv)
- c*dt * div(Nbar * DIplus[dq])
- eta*dt * div_sym_kappa(dv)
- c*zeta*I22*dt/(2*m0) * div_kappaM4(dv)
- dt * gradQ_dot_mu(qbar_raw, DIplus[dq]).
```

All right-hand old-state terms are fixed.

## Coupled Interface

```matlab
[JdU, jvp_terms] = BE2_jvp_residual_coupled_second_order_periodic( ...
    U_base_vec, dU_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts)
```

The output is packed with the same `[q1,...,q5,v1,v2,v3]` interleaved unknown
ordering as the coupled residual.
