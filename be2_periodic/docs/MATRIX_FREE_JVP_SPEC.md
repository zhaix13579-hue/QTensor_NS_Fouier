# Matrix-Free JVP Spec

Round 11 wraps the Round 10 frozen-context analytic coupled JVP as a
matrix-free linear operator.  It does not implement a Newton nonlinear
driver, does not add a production time stepper, and does not use residual
differences as a matrix-vector product.

## Operator API

```matlab
op = BE2_make_jvp_operator_periodic( ...
    U_base_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts)
```

The operator contains:

- `op.apply`
- `op.size`
- `op.U_base_vec`
- `op.R_base`
- `op.R_base_norm`
- `op.ctx`
- `op.params_summary`
- `op.opts_summary`

`op.apply(dU)` calls

```matlab
BE2_jvp_residual_coupled_second_order_periodic(...)
```

with the same frozen history/context assumptions as Round 10.  It does not
call residual differencing.

For tests and callers that prefer a named function:

```matlab
JdU = BE2_apply_jvp_operator_periodic(op, dU)
```

## GMRES Smoke Use

The operator can be passed to MATLAB `gmres` as a function handle:

```matlab
[dU, flag, relres, iter, resvec] = gmres(op.apply, -op.R_base, restart, tol, maxit);
```

Round 11 tests only that the analytic matrix-free operator is callable by
GMRES and can reduce the linearized residual in a small case.  No Newton
outer iteration is implemented.
