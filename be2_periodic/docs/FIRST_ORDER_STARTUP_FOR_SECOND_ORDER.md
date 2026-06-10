# First-Order Startup For Second-Order Smoke Experiments

The periodic second-order scheme needs previous and current states. Protocol V2
allows a first-step startup before applying the second-order smoke stepper.

The smoke startup helper is:

```matlab
[state1, startup_info] = BE2_step1_startup_newton_smoke(state0, ops, params, opts)
```

`state1` is arranged as:

```matlab
state1.q_prev = q0;
state1.q_cur  = q1;
state1.v_prev = v0;
state1.v_cur  = v1;
state1.p_cur  = p1;
state1.t_cur  = dt;
state1.step   = 1;
```

This helper is smoke-only. It uses existing Newton smoke machinery with
duplicated initial history to create a conservative first-step history for
short convergence experiments. It is not a production stepper and does not
modify residual or JVP formulas.

Required diagnostics:

- q remains admissible;
- pressure-projected velocity has small divergence;
- pressure mean is near zero;
- input state is not mutated.
