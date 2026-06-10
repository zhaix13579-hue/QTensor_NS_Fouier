# Complete Scheme With Startup L2 Audit

The complete-scheme L2 audit is implemented by
`BE2_complete_scheme_full_parameter_startup_L2_experiment`.

For every `ntime`, the run uses:

1. `dt = T / ntime`;
2. exact manufactured state at `t0`;
3. matched startup forcing at `t0 + dt`;
4. `BE2_step1_full_parameter_startup_periodic` to build
   `(q^0, q^1, v^0, v^1, p^1)`;
5. full continuous-forced second-order smoke steps for the remaining time;
6. midpoint continuous forcing in every second-order step;
7. direct final-time L2 comparison with the exact manufactured solution.

The same experiment object also stores an exact-history body-scheme control.
The report separates:

```text
exact-history body-scheme L2 check
complete-scheme with full-parameter startup L2 check
```

The audit is experiment-only and does not add a production trajectory runner.
