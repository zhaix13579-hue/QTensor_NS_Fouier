# Temporal Convergence Smoke Experiment Spec

## Scope

This round adds a small deterministic periodic second-order time-convergence
smoke experiment. It is not a production convergence study and does not make a
final second-order accuracy claim.

The experiment is limited to:

- small periodic grid, default `Nx=Ny=4`;
- short final time, default `T=2e-5`;
- time steps `[1e-5, 5e-6, 2.5e-6]`;
- existing Newton smoke stepper;
- finest time-step result as the reference.

## Initial State

`BE2_make_convergence_initial_state(ops, params, opts)` returns:

```matlab
state0.q_prev
state0.q_cur
state0.v_prev
state0.v_cur
state0.p_cur
state0.t_cur
state0.step
```

The initial fields are smooth, periodic, deterministic, q-admissible, and away
from the physical q boundary. The first version uses equal previous/current q
and v states as a conservative startup for the smoke experiment.

## Short Smoke Run

`BE2_run_short_newton_smoke_trajectory(state0, ops, params, opts)` calls
`BE2_step2_newton_smoke` for a small number of steps. The helper is named with
`short`, `smoke`, and `trajectory` to make its limited purpose explicit.

It records only lightweight diagnostics:

- residual reduction ratio;
- q admissibility and q-margin distances;
- divergence after projection;
- pressure mean;
- solver reason.

It does not save closure blocks or write large trajectory output.

## Error Norms

`BE2_compute_state_error_norms(state_coarse, state_ref, ops, params, opts)`
computes same-grid errors:

```matlab
err.q_l2
err.v_l2
err.p_l2
err.q_linf
err.v_linf
err.p_linf
err.combined_l2
```

Pressure is compared after removing each state's spatial mean.

## Observed Order

`BE2_estimate_temporal_order(errors, dt_list)` computes

```text
log(e_dt / e_dt2) / log(dt / dt2)
```

for q, v, p, and combined L2 errors. Nonpositive or nonfinite errors produce
warnings instead of hard failures.

## Interpretation

The smoke experiment checks that the convergence machinery runs and that the
diagnostics are finite and reproducible. If the errors are near roundoff or do
not decrease, the report is marked not informative. Even when informative, it
is still only a short smoke diagnostic, not production-grade temporal accuracy
validation.
