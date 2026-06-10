# FFT Startup Parameter Mismatch Analysis

The Round 28 FFT first-order startup was mapped from the normalized periodic
FFT C++ kernel.  That kernel does not carry explicit full BE2 factors for
`c`, `zeta`, `I22`, and `m0`.

Round 32 compares two regimes:

- `normalized`: `c = zeta = I22 = m0 = 1`
- `current`: `c = 0.7`, `zeta = 0.8`, `I22 = 0.9`, `m0 = 1.2`

The experiment helper is:

```matlab
cmp = BE2_compare_startup_parameter_regimes(opts)
```

For each regime it records:

- `BE2_startup_parameter_compatibility_audit`
- one-step FFT startup error orders
- small unforced ntime-doubling self-convergence orders

The helper does not force full BE2 parameters into the FFT startup residual.
If parameterized first-order startup is required, it should be implemented in a
later round with an explicit formula map.

