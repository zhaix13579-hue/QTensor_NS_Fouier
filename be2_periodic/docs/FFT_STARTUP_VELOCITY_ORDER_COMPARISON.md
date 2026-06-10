# FFT Startup Velocity Order Comparison

Round 29 compares old startup policies with the Round 28 FFT first-order
startup in the same small-grid convergence smoke protocol.

The comparison is intentionally smoke-scale:

```text
Nx = Ny = 4
T = 2e-5
dt_list = [1e-5, 5e-6, 2.5e-6]
dt_ref = 1.25e-6
```

The conclusion categories are:

```text
fft_startup_improves_velocity_order
startup_policy_not_dominant
legacy_startup_worse
fft_startup_problem_detected
unresolved
```

A low velocity order under FFT startup is not interpreted as a production BE2
failure.  Round 27 already showed the full continuous-forced exact-state
residual has the expected local residual scaling.  The Round 29 comparison only
tests whether the observed low velocity order in the existing smoke protocol is
explained by startup policy.
