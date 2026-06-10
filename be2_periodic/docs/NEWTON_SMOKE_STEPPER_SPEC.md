# Round 16 Newton Smoke Stepper

## Scope

Round 16 adds one experimental Newton smoke step interface.  It combines the
existing Newton smoke nonlinear residual solve with the existing periodic
second-order pressure projection.

It is not a production time stepper and not a trajectory runner.

## Interface

```matlab
[state_new, step_info] = BE2_step2_newton_smoke( ...
    q_prev, q_cur, v_prev, v_cur, p_cur, ops, params, opts)
```

The fixed field conventions remain:

```text
q-field: Ny x Nx x 5
v-field: Ny x Nx x 3
```

## Algorithm

1. Build the initial unknown:

```matlab
U0 = BE2_initial_guess_second_order(q_cur, q_prev, v_cur, v_prev, ops, params, opts);
```

2. Run the bounded Newton smoke nonlinear solve:

```matlab
[U_sol, solve_info] = BE2_newton_smoke_solve( ...
    U0, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
```

3. Unpack:

```matlab
[q_new, v_tilde_new] = BE2_unpack_unknown_qv(U_sol, ops);
```

4. Apply the existing periodic pressure projection:

```matlab
[v_new, p_new, proj_info] = BE2_project_velocity_second_order( ...
    v_tilde_new, p_cur, ops, params);
```

5. Return shifted state:

```matlab
state_new.q_prev = q_cur;
state_new.q_cur  = q_new;
state_new.v_prev = v_cur;
state_new.v_cur  = v_new;
state_new.p_cur  = p_new;
state_new.v_tilde_new = v_tilde_new;
```

The pressure projection is applied only after the nonlinear residual solve.
The residual and Newton smoke solve do not apply pressure projection.

## Diagnostics

`step_info` contains:

- `solve_info`
- `proj_info`
- `initial_residual_norm`
- `final_residual_norm`
- `residual_reduction_ratio`
- `div_before_projection`
- `div_after_projection`
- `div_reduction_ratio`
- `pressure_mean`
- `q_margin`
- `q_admissible`
- `used_analytic_jvp`
- `step_accepted`
- `reason`

`BE2_step_diagnostics_summary(step_info)` extracts a compact report.

## Guardrails

Round 16 keeps scaling diagnostics outside the solver default path.  It does
not add a production stepper, trajectory runner, long run, Dirichlet/LGL
second-order path, or changes to residual/JVP formulas.
