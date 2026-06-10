# Fine-Grained Profiling Protocol

Round 45 profiling is passive. It records timing and call counts only, and it does not modify residual, JVP, closure, Newton, GMRES, projection, or export formulas.

Default profiling is off. A profiled run sets:

```matlab
opts.profile_runtime = true;
opts.profile_fine_grained = true;
```

The measured stages are nested diagnostic timers, so fractions are not exclusive. Pressure remains diagnostic-only, and the solver remains not fully production-validated.
