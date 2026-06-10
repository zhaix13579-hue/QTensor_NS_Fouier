# Paper Ready L2 Tables Spec

Round 35 exports meeting/paper-ready tables in CSV, Markdown, and LaTeX forms.

Primary error table:

```text
case_name, Nx, Ny, T, ntime, dt, q_l2, v_l2, vtilde_l2, combined_qv_l2
```

Primary order table:

```text
case_name, Nx, Ny, T, dt_pair,
q_l2_order, v_l2_order, vtilde_l2_order, combined_qv_l2_order
```

Acceptance table:

```text
case_name, primary_L2_pass, q_L2_pass, v_L2_pass,
combined_qv_L2_pass, last_valid_order_q, last_valid_order_v,
last_valid_order_combined_qv, reason
```

The primary LaTeX tables contain primary L2 metrics and pass/fail only.
They do not include pressure pass/fail columns.
