# Future Production Stepper API Draft

This document is an interface draft only. It does not authorize or implement a production stepper in the current round.

## Proposed Step Interface

```matlab
[state_new, step_info] = BE2_step2_newton_periodic( ...
    state_old, ops, params, opts)
```

## `state_old`

```matlab
state_old.q_prev
state_old.q_cur
state_old.v_prev
state_old.v_cur
state_old.p_cur
state_old.t_cur
state_old.step
```

Shape conventions remain unchanged:

- scalar field: `Ny x Nx`
- q-field: `Ny x Nx x 5`
- v-field: `Ny x Nx x 3`
- coupled unknown packing: `[q_new(:); v_tilde_new(:)]`

## `state_new`

```matlab
state_new.q_prev
state_new.q_cur
state_new.v_prev
state_new.v_cur
state_new.p_cur
state_new.t_cur
state_new.step
```

Expected state shift:

```matlab
state_new.q_prev = state_old.q_cur;
state_new.q_cur  = q_new;
state_new.v_prev = state_old.v_cur;
state_new.v_cur  = v_new;
state_new.p_cur  = p_new;
state_new.t_cur  = state_old.t_cur + params.dt;
state_new.step   = state_old.step + 1;
```

## `step_info`

```matlab
step_info.nonlinear
step_info.linear
step_info.projection
step_info.q_margin
step_info.energy
step_info.runtime
step_info.status
```

Minimum diagnostic expectations:

- `step_info.nonlinear`: residual norms, reduction ratio, iteration count, accepted alpha history, reason.
- `step_info.linear`: GMRES flags, relative residuals, iteration history, matrix-free operator status.
- `step_info.projection`: divergence before/after projection, pressure mean, projection solve status.
- `step_info.q_margin`: min/max q eigenvalues, distances to physical bounds, warning flags.
- `step_info.energy`: optional energy-like diagnostics once the production invariant policy is defined.
- `step_info.runtime`: timing for residual, JVP, GMRES, closure, projection, and total step.
- `step_info.status`: accepted/rejected state, failure reason, and warning list.

## Non-Goals For Current Tree

- No production function with this name is currently implemented.
- No trajectory runner is currently implemented.
- No long-run output or checkpoint policy is currently implemented.
- No Dirichlet/LGL second-order variant is currently implemented.
