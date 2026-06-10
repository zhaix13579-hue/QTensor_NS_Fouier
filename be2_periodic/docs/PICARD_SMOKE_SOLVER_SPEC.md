# Picard Smoke Solver Spec

Round 08 adds an experimental damped Picard smoke solver and one-step smoke
interface.  These routines exist only to verify that the periodic
second-order coupled residual can drive a small-step advance.  They are not
the final nonlinear solver.

This round still does not implement Newton-GMRES, analytic coupled JVP,
finite-difference JVP, finite-difference matvecs, operator splitting, or any
Dirichlet/LGL second-order version.

## q-Field Admissibility

`BE2_is_qfield_admissible(q, opts)` checks the physical Q eigenvalue range
for `q_new`:

```text
lambda_i > -1/3
lambda_i <  2/3
```

with safety margin `opts.admissibility_margin`, default `1e-10`.

This check is not the same as the `Q_epsilon` projection used for closure
assembly.  The smoke solver never projects `q_new`; it only backtracks along
a line segment.

## q Line Search

`BE2_line_search_admissible_qfield(q_base, q_proposed, opts)` tries

```text
q_trial = q_base + alpha * (q_proposed - q_base)
```

starting with `alpha=1` and halving until `q_trial` is admissible.  If
`alpha < opts.picard_min_alpha`, the routine reports failure.  It does not
replace the proposed state by a projected field.

## Initial Guess

`BE2_initial_guess_second_order` defaults to

```text
q_guess = q_cur
v_guess = v_cur
```

Optionally, with `opts.initial_guess_theta`, it attempts

```text
q_guess = q_cur + theta * (q_cur - q_prev)
v_guess = v_cur + theta * (v_cur - v_prev)
```

and backtracks the q guess if needed.

## Picard Smoke Solver

For current unknown `U_k = [q_k, v_k]`, the solver computes the Round 06
coupled residual `R_k = [RQ_k, Rv_k]` and proposes

```text
q_proposed = q_k - omega_q * RQ_k
v_proposed = v_k - omega_v * Rv_k / max(rho_s, eps)
```

with default `omega_q = omega_v = 0.2`.  The update is damped by q
admissibility backtracking and, by default, by residual-decrease
backtracking.

Stopping is based on

```text
norm(R_k) / max(1, norm(U_k)) < opts.picard_res_tol
```

or reaching `opts.picard_max_iter`.

## Smoke Stepper

`BE2_step2_picard_smoke`:

1. Builds an initial guess.
2. Calls `BE2_picard_smoke_solve`.
3. Unpacks `q_new, v_tilde_new`.
4. Calls `BE2_project_velocity_second_order` to obtain `v_new, p_new`.
5. Returns shifted state:
   - `q_prev <- q_cur`
   - `q_cur <- q_new`
   - `v_prev <- v_cur`
   - `v_cur <- v_new`
   - `p_cur <- p_new`

The pressure projection is the existing incompressibility correction and is
not performed inside the residual.
