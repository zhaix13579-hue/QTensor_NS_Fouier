# Pressure Correction Manufactured Test

This test isolates the second-order pressure correction from the coupled Q/v
nonlinear solver.

## Derivation

The second-order correction is:

```text
rho_s (v^{n+1} - v_tilde^{n+1})/dt
+ (grad p^{n+1} - grad p^n)/2 = 0
```

Therefore:

```text
v_tilde^{n+1}
= v_exact^{n+1}
+ dt/(2 rho_s) grad(p_exact^{n+1} - p_exact^n)
```

Using this exact temporary velocity, the existing projection helper should
recover:

```text
v_new ~= v_exact^{n+1}
p_new ~= p_exact^{n+1}
```

up to spectral discretization and pressure gauge.

## Interfaces

```matlab
out = BE2_pressure_correction_manufactured_step(tn, dt, ops, params, opts)
report = BE2_pressure_correction_accuracy_experiment(opts)
```

The experiment checks multiple `dt` values and reports:

- velocity error
- zero-mean pressure error
- pressure-gradient error
- projected divergence
- observed orders if errors are above roundoff

If errors are at spectral roundoff, the experiment is marked non-informative for
order but successful for projection exactness.
