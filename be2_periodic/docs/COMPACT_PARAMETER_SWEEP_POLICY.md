# Compact Parameter Sweep Policy

Status: Round 40 bounded parameter smoke policy. This is not a broad parameter validation.

## Default Cases

The compact sweep runs:

```text
baseline
eta_half
eta_double
rho_s_half
rho_s_double
c_half
c_one_point_five
```

Default solver settings:

```text
Nx = 4
Ny = 4
num_steps = 3
initial_case = case_03_mixed_qv_smooth
```

## Conclusions

Legal conclusions:

```text
compact_parameter_sweep_passed
some_parameter_cases_failed
closure_failure_detected
newton_failure_detected
projection_threshold_exceeded
q_margin_threshold_exceeded
unresolved
```

All failure cases must retain explicit reasons and threshold diagnostics.
