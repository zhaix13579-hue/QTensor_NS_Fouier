# L2 Second-Order Verification Protocol

This Round 34 protocol verifies only L2 time accuracy for the full BE2
periodic manufactured problem.  The primary metrics are:

```text
q_l2
v_l2
vtilde_l2
combined_qv_l2 = sqrt(q_l2^2 + v_l2^2)
```

Pressure diagnostics are reported as `p_zero_mean_l2` and `gradp_l2`, but
they are not part of the pass/fail criterion.

The controlled verification uses:

- full BE2 continuous-forced manufactured exact fields;
- exact state at `t0`;
- matched full-parameter first-order startup forcing at `t0 + dt`;
- full continuous-forced second-order BE2 steps after startup;
- midpoint forcing for every second-order step;
- direct comparison against the exact manufactured state at final time.

The body-scheme control remains the exact-history solve.  The complete scheme
uses `startup_policy = "full_parameter_first_order_startup"`.

Unforced short Cauchy tests are diagnostic only and are not used as the
primary L2 second-order verification criterion.
