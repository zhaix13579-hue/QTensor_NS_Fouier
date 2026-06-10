# Startup Consistency Audit Spec

Round 32 diagnoses whether the Round 31 ntime-doubling first-order trend is
dominated by the step-1 startup layer.

Scope:

- Use experiment-only helpers.
- Do not modify second-order BE2 residuals or analytic JVPs.
- Do not add a production trajectory runner, stepper, or Newton-GMRES solver.
- Keep pressure and pressure-gradient diagnostics separate from primary q/v
  convergence metrics.

Primary helper:

```matlab
audit = BE2_startup_one_step_error_audit(opts)
```

The audit constructs manufactured exact fields at `t0`, runs
`BE2_step1_startup_periodic` for one startup step, and compares the returned
`q^1`, projected `v^1`, optional `v_tilde^1`, and `p^1` against the exact
fields at `t0 + dt`.

The comparison is diagnostic, not a proof that the startup solves the same
manufactured forced equation.  If parameter compatibility warnings are present,
the conclusion is allowed to be
`startup_parameter_mismatch_suspected`.

