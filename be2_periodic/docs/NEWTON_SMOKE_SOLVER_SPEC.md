# Round 13 Newton Smoke Solver

## Scope

Round 13 adds a bounded experimental nonlinear residual loop that repeatedly
uses the Round 12 one-shot Newton correction proposal.  It is intended to
verify that accepted proposals can be reused on small periodic cases.

It is not a production Newton-GMRES solver, not a time stepper, and not a
trajectory runner.

## Interface

```matlab
[U_sol, solve_info] = BE2_newton_smoke_solve( ...
    U0, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts)
```

The packed unknown remains

```text
U = [q_new, v_tilde_new]
```

with grid-major interleaved component order

```text
[q1, q2, q3, q4, q5, v1, v2, v3].
```

## Algorithm

1. Evaluate the coupled residual at `U0`.
2. Initialize the solver-independent residual monitor.
3. For at most `opts.newton_smoke_max_iter` attempts:
   - call `BE2_newton_proposal_once`;
   - accept only if the proposal accepts its own residual-decreasing,
     q-admissible trial;
   - update `U_current`;
   - append residual, GMRES, alpha, and q-eigenvalue diagnostics;
   - stop if the relative residual is below
     `opts.newton_smoke_res_tol`.
4. If a proposal is rejected, stop and report the rejection reason.

The smoke loop does not call pressure projection, does not advance stored
time levels, and does not modify residual formulas.

## Defaults

Round 13 adds:

```matlab
opts.newton_smoke_max_iter = 6;
opts.newton_smoke_res_tol = 1e-10;
opts.newton_smoke_require_monotone = true;
opts.newton_smoke_min_reduction = 0.0;
```

The linear corrections continue to use the Round 11 matrix-free analytic JVP
operator through the Round 12 GMRES correction wrapper.

## Diagnostics

`solve_info` records:

- `converged`
- `iterations`
- `reason`
- `initial_residual_norm`
- `final_residual_norm`
- `residual_reduction_ratio`
- `residual_norms`
- `alpha_history`
- `gmres_flags`
- `gmres_relres`
- `gmres_iters`
- `q_min_lambda_history`
- `q_max_lambda_history`
- `used_analytic_jvp`
- `monitor`

`iterations` is the number of accepted proposals.  `residual_norms` contains
the initial residual followed by accepted-trial residuals.  `alpha_history`
and `gmres_*` contain one record for each attempted proposal.

## Guardrails

Round 13 does not add:

- a production Newton-GMRES solver;
- a production second-order time stepper;
- a trajectory runner;
- pressure projection inside the smoke loop;
- changes to the Round 04/05/06 residual formulas;
- changes to Round 07/09 fixtures;
- a Dirichlet/LGL second-order path.
