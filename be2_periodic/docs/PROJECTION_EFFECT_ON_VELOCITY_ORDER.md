# Projection Effect On Velocity Order

The Newton smoke residual solves for `v_tilde_new`; the pressure projection then
produces the divergence-reduced velocity `v_new`.

Round 21 compares:

```matlab
v_tilde_new
v_cur
v_cur - v_tilde_new
div(v_tilde_new)
div(v_cur)
```

The helper is:

```matlab
cmp = BE2_compare_vtilde_vprojected_errors(run_coarse, run_ref, ops, params, opts)
```

Interpretation:

- If `v_tilde` is near second order and projected velocity is lower order,
  projection or pressure correction is suspected.
- If `v_tilde` and projected velocity have similar order, the lower velocity
  order is not isolated to the projection step.
- If projection reduces divergence but the velocity order remains low, startup,
  reference quality, or the velocity residual path remain candidates.

This remains a smoke diagnostic. It is not a production trajectory runner or a
production pressure-correction analysis.
