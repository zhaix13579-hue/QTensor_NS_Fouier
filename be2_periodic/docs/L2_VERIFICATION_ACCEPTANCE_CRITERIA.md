# L2 Verification Acceptance Criteria

Round 34 acceptance is implemented by `BE2_l2_order_acceptance_check`.

Default order window:

```text
primary_order_lower_bound = 1.85
primary_order_upper_bound = 2.15
```

The primary pass checks are:

- last valid `q_l2` order is at least `1.85`;
- last valid `v_l2` order is at least `1.85`;
- last valid `combined_qv_l2` order is at least `1.85`;
- primary errors are monotone decreasing;
- `qbar_projection_count = 0`;
- `q` remains admissible;
- divergence after projection is small;
- all smoke solves report success.

`vtilde_l2` is observed and reported.  Pressure orders are diagnostic only and
do not affect pass/fail.
