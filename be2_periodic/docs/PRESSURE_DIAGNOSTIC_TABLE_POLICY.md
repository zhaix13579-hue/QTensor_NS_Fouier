# Pressure Diagnostic Table Policy

Round 35 keeps pressure diagnostics separate from primary L2 accuracy tables.

The pressure diagnostic table may include:

```text
case_name
dt
p_zero_mean_l2
gradp_l2
p_zero_mean_order
gradp_order
diagnostic_only = true
```

Pressure diagnostics do not participate in:

- `combined_qv_l2`;
- primary L2 pass/fail;
- primary LaTeX acceptance columns.

Do not claim pressure second-order accuracy from the Round 35 primary
verification workflow.
