# Startup Transient Effect On Self-Convergence

Round 31 measured reference-free adjacent ntime-doubling differences in the
unforced smoke setup.  Those differences include the startup step, so a
first-order startup transient can dominate the final Cauchy metric when the
run is short.

Round 32 isolates this by comparing:

- full continuous-forced manufactured solve with exact history
- unforced self-convergence with FFT first-order startup
- optionally unforced self-convergence with legacy smoke startup

The helper is:

```matlab
iso = BE2_ntime_doubling_startup_isolation(opts)
```

The exact-history case and unforced cases are different equations, so their
orders are not interpreted as a direct head-to-head proof.  They are used to
answer whether the ntime-doubling machinery can recover second order under a
controlled history and whether the unforced FFT-startup path remains first
order.

