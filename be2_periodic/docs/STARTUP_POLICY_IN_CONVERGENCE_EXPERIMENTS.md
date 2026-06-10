# Startup Policy In Convergence Experiments

Round 29 makes convergence and velocity smoke experiments startup-policy aware.

Supported policies:

```text
fft_first_order_startup
full_parameter_first_order_startup
legacy_smoke_startup
first_order_startup
constant_history
```

The recommended default for second-order convergence smoke experiments is now:

```text
opts.startup_policy = "fft_first_order_startup"
```

The policy is applied through:

```text
BE2_apply_startup_policy(state0, ops, params, opts)
```

`fft_first_order_startup` calls the Round 28 startup path:

```text
BE2_step1_startup_periodic
```

It consumes one time step and returns the second-order history:

```text
q_prev = q^0
q_cur  = q^1
v_prev = v^0
v_cur  = v^1
p_cur  = p^1
t_cur  = t^0 + dt
step   = 1
```

`constant_history` consumes no time step and is retained only as a diagnostic
baseline.

The older `first_order_startup` and `legacy_smoke_startup` policies remain
available for comparison and fallback diagnostics.

`full_parameter_first_order_startup` calls the Round 33 path:

```text
BE2_step1_full_parameter_startup_periodic
```

It consumes one time step and uses the same first-order pressure update
`p_new = p_old + phi`, but its startup residual includes the full BE2
`c/zeta/I22/m0` coefficient convention.
