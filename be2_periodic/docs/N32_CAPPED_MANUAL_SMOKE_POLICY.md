# N32 Capped Manual Smoke Policy

Status: Round 41 manual `n=32` smoke policy. This helper is not part of the default full test suite.

## Manual Scope

Recommended manual settings:

```text
Nx = 32
Ny = 32
num_steps = 4
initial_case = case_03_mixed_qv_smooth
save_lightweight = true
save_restart_history = true
output_stride = 1
runtime_cap_seconds = 900
```

## Status Values

```text
not_run_manual_only
completed
runtime_cap_reached
failed
```

Manual `n=32` output is bounded smoke evidence only. It is not large-grid production validation.
