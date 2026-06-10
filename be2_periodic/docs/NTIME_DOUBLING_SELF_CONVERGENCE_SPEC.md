# Ntime-Doubling Self-Convergence Spec

Round 31 uses reference-free Cauchy convergence.  For each `ntime = N`,
the experiment independently runs the same initial condition to the same final
time

```text
dt = T / N
```

and compares adjacent time refinements:

```text
E_N(q)      = ||q_{2N}(T) - q_N(T)||
E_N(v)      = ||v_{2N}(T) - v_N(T)||
E_N(vtilde) = ||vtilde_{2N}(T) - vtilde_N(T)||
E_N(qv)     = sqrt(E_N(q)^2 + E_N(v)^2)
```

The observed order is

```text
order_N = log2(E_N / E_{2N})
```

Pressure is not included in `combined_qv_l2`.  Zero-mean pressure and pressure
gradient differences are reported only as auxiliary diagnostics.

The default startup policy for unforced self-convergence is the Round 28 FFT
first-order startup:

```text
startup_policy = fft_first_order_startup
```

The framework is experiment-only and does not modify second-order residual or
JVP formulas.
