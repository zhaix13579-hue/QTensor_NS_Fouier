# Stress Matrix Validation Spec

Status: Round 41 bounded stress-matrix smoke validation. This is not a broad parameter scan.

## Representative Cases

The default matrix uses eight selected combinations:

```text
case_01 baseline_mixed + default
case_02 near_boundary_q + default
case_03 stronger_velocity + default
case_04 baseline_mixed + eta_half
case_05 baseline_mixed + rho_s_half
case_06 baseline_mixed + c_one_point_five
case_07 near_boundary_q + tighter_newton
case_08 stronger_velocity + c_one_point_five
```

Default settings:

```text
Nx = 4
Ny = 4
num_steps = 3
runtime_cap_seconds = 120
```

No threshold is relaxed for stress cases.
