# Round 12 Newton Correction Proposal

This document fixes the experimental single-correction interface used before
adding any nonlinear Newton driver.

## Scope

Round 12 adds one damped Newton correction proposal for the periodic
second-order coupled residual.  It is not a nonlinear outer loop, not a
production time stepper, and not a long-time trajectory driver.

The unknown remains the Round 06 packed vector

```text
U = [q_new, v_tilde_new]
```

with grid-major interleaved order

```text
[q1, q2, q3, q4, q5, v1, v2, v3].
```

## Linear Correction

The matrix-free operator is constructed by

```matlab
op = BE2_make_jvp_operator_periodic( ...
    U_base, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
```

It applies the Round 10 frozen-context analytic coupled JVP.  The linear
correction solves

```text
J(U_base) * deltaU = -R(U_base)
```

through

```matlab
[deltaU, lin_info] = BE2_gmres_solve_jvp_correction(op, op.R_base, opts);
```

The wrapper only uses `op.apply` as the MATLAB `gmres` matvec.

## Proposal Line Search

The trial state is

```text
U_trial = U_base + alpha * deltaU.
```

The update uses `+ deltaU` because the linear solve already targets
`J*deltaU = -R`.

`BE2_line_search_newton_proposal` starts from `alpha=1` and halves `alpha`
until:

1. the unpacked `q_trial` is physically admissible;
2. the coupled residual norm passes the configured decrease condition.

The default condition is Armijo:

```text
norm(R_trial) <= (1 - opts.newton_armijo_c * alpha) * norm(R_base).
```

If `opts.newton_armijo_c <= 0`, the condition falls back to strict monotone
decrease:

```text
norm(R_trial) < norm(R_base).
```

The line search never projects `q_trial`; it only rejects or backtracks.

## One-Shot Interface

```matlab
[U_trial, proposal_info] = BE2_newton_proposal_once( ...
    U_base, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts)
```

The returned diagnostics include:

- GMRES status and residual history in `proposal_info.lin_info`;
- line-search status in `proposal_info.ls_info`;
- base and trial coupled residual norms;
- residual reduction ratio;
- accepted flag;
- correction norm;
- accepted `alpha`;
- `used_analytic_jvp=true`.

## Defaults

Round 12 adds these conservative defaults:

```matlab
opts.gmres_restart = [];
opts.gmres_tol = 1e-6;
opts.gmres_maxit = 30;
opts.newton_min_alpha = 1e-12;
opts.newton_max_line_search = 50;
opts.newton_armijo_c = 1e-4;
opts.newton_require_residual_decrease = true;
```

## Forbidden Work

Round 12 does not add:

- a full Newton nonlinear driver;
- a production second-order time stepper;
- a pressure projection step inside residual or proposal;
- any Dirichlet/LGL second-order path;
- any change to the Round 04/05/06 residual formulas;
- any change to the Round 07/09 fixtures.
