# Multi-Restart Chain Protocol

Status: Round 40 restart-chain validation for the production-candidate periodic BE2 workflow. This is not a fully production-validated solver.

## Default Bounded Case

```text
Nx = 8
Ny = 8
initial_case = case_03_mixed_qv_smooth
total_steps = 8
segment_steps = 2
save_restart_history = true
save_lightweight = true
tolerance = 1.0e-9
```

## Acceptance

Primary restart-chain agreement uses:

```text
q_l2
v_l2
combined_qv_l2
```

Each must be at or below tolerance. Pressure is reported as `p_zero_mean_l2` and remains diagnostic-only.

The chain must also report zero closure and Newton failures.
