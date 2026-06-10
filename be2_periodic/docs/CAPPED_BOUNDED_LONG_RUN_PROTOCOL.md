# Capped Bounded Long Run Protocol

Status: Round 41 bounded long-run smoke protocol for the production-candidate periodic BE2 workflow. This is not a fully production-validated solver.

## Default Test Scope

```text
Nx = 8
Ny = 8
num_steps = 12
initial_case = case_03_mixed_qv_smooth
save_lightweight = true
save_restart_history = true
output_stride = 2
runtime_cap_seconds = 120
```

The runtime cap is a safety stop. If the cap is reached, the helper returns:

```text
reason = runtime_cap_reached
conclusion = runtime_cap_reached
```

This is reported as an incomplete run, not as a mathematical solver failure.

Pressure remains diagnostic-only and is not part of primary q/v acceptance.
