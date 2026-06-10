# Coupled Residual Spec

Round 06 adds a coupled residual wrapper for the periodic second-order
prototype.  This layer combines the Round 04 Q residual and the Round 05
momentum residual.  It does not implement a time stepper, Picard solver,
Newton-GMRES, JVP solver, operator splitting, pressure projection, or a
Dirichlet/LGL second-order variant.

## Shape Convention

The existing Round 03 field shapes remain unchanged:

- scalar field: `Ny x Nx`
- q-field: `Ny x Nx x 5`
- v-field: `Ny x Nx x 3`

## Coupled Unknown

The coupled unknown is

```text
U = [q_new, v_tilde_new].
```

At every grid point the eight components are ordered as

```text
[q1, q2, q3, q4, q5, v1, v2, v3].
```

The packed vector uses grid-major interleaved order:

```text
Uvec(1:8:end) = q1(:)
Uvec(2:8:end) = q2(:)
Uvec(3:8:end) = q3(:)
Uvec(4:8:end) = q4(:)
Uvec(5:8:end) = q5(:)
Uvec(6:8:end) = v1(:)
Uvec(7:8:end) = v2(:)
Uvec(8:8:end) = v3(:)
```

Use `BE2_pack_unknown_qv` and `BE2_unpack_unknown_qv` for this format.

## Interface

```matlab
[R, terms] = BE2_residual_coupled_second_order_periodic( ...
    U_new_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts)
```

The wrapper unpacks `U_new_vec`, builds

```matlab
ctx = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_cur, v_prev, ops, params, opts);
```

then calls

```matlab
[RQ, termsQ] = BE2_residual_Q_second_order_periodic(q_new, v_tilde_new, q_cur, ctx, ops, params, opts);
[Rv, termsV] = BE2_residual_momentum_second_order_periodic(v_tilde_new, q_new, p_cur, v_cur, q_cur, ctx, ops, params, opts);
```

and returns

```matlab
R = BE2_pack_unknown_qv(RQ, Rv);
```

## Diagnostics

The returned `terms` struct contains:

- `terms.ctx`
- `terms.Q`
- `terms.V`
- `terms.RQ_norm`
- `terms.Rv_norm`
- `terms.R_norm`
- `terms.projection_count`
- `terms.max_projection_correction`
- `terms.radau_nq`

By default the full context is returned in `terms.ctx`.  Setting
`opts.return_full_context_terms = false` keeps only compact context
diagnostics.
