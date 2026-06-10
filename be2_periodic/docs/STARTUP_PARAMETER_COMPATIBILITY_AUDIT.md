# Startup Parameter Compatibility Audit

The Round 28 FFT first-order startup follows the normalized C++ periodic FFT
kernel.  That reference kernel includes:

```text
rho_s, eta, c02, c21, c22, c24
```

It does not include separate first-order startup factors:

```text
c, zeta, I22, m0
```

Round 29 therefore adds:

```text
BE2_startup_parameter_compatibility_audit(params, opts)
```

The audit records a warning if:

```text
c    != 1
zeta != 1
I22  != 1
m0   != 1
```

The warning does not stop smoke experiments.  It is reported so convergence
results are not overinterpreted when second-order parameters are outside the
normalized first-order startup reference regime.
