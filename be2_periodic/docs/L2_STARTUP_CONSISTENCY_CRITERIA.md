# L2 Startup Consistency Criteria

Round 33 evaluates only one-step L2 startup consistency for:

```text
q^1
v^1
combined q/v
```

The primary errors are:

```text
q_l2
v_l2
combined_qv_l2 = sqrt(q_l2^2 + v_l2^2)
```

`vtilde_l2` is reported as a diagnostic primary-adjacent field, but the main
success criterion for this round is the projected velocity `v`.

## Allowed Conclusions

The one-step audit conclusion is one of:

```text
full_parameter_startup_L2_second_order
full_parameter_startup_L2_below_second_order
solver_tolerance_limited
non_informative_roundoff
unresolved
```

Pressure and pressure-gradient errors are diagnostics only and are excluded
from `combined_qv_l2`.
