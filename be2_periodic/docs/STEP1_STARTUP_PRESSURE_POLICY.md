# Step-1 Startup Pressure Policy

The first-order periodic FFT startup uses a first-order pressure projection:

```text
Delta phi = rho_s/dt * div(v_tilde)
v_new = v_tilde - dt/rho_s * grad(phi)
p_new = p_old + phi
```

The pressure is then shifted to zero mean.

This must remain distinct from the second-order pressure correction:

```text
Delta phi = rho_s/dt * div(v_tilde)
v_new = v_tilde - dt/rho_s * grad(phi)
p_new = p_old + 2*phi
```

The startup projection is implemented in:

```text
be2_periodic/src/startup/BE2_project_velocity_first_order.m
```

The second-order projection remains implemented in:

```text
be2_periodic/src/projection/BE2_project_velocity_second_order.m
```

Round 28 tests explicitly check that the two pressure update factors are not
mixed.
