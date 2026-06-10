# Formula Spec

Long-term target: periodic boundary conditions, Fourier spectral spatial
discretization, direct coupled second-order Beris-Edwards format, and CN
pressure correction.

Second-order extrapolated and midpoint quantities:

```text
bar_Q = (3*Q^n - Q^{n-1})/2
bar_v = (3*v^n - v^{n-1})/2
tilde_Q_half = (Q^{n+1} + Q^n)/2
tilde_v_half = (tilde_v^{n+1} + v^n)/2
```

Round 01 only builds foundational tools. It does not implement the residual,
JVP, Newton-GMRES, or a time stepper.

The first implementation is periodic/Fourier. It is not a Dirichlet/LGL
second-order migration.

