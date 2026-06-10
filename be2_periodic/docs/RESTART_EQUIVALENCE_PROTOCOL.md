# Restart Equivalence Protocol

Status: Round 39 workflow usability check for the production-candidate periodic BE2 solver. This is not a fully production-validated solver.

## Purpose

The restart equivalence check compares:

1. one uninterrupted periodic run, and
2. one split run that saves restart-capable lightweight state and continues through `BE2_restart_periodic_case_from_lightweight`.

The check validates workflow reproducibility without changing any residual, JVP, startup, closure, or projection formula.

## Default Smoke Case

```text
Nx = 4
Ny = 4
num_steps_total = 6
split_step = 3
initial_case = case_03_mixed_qv_smooth
save_restart_history = true
tolerance = 1.0e-10
```

## Primary Comparison

The primary pass/fail quantities are:

```text
q_l2
v_l2
combined_qv_l2
```

Each must be at or below the configured tolerance. The combined norm includes only q and v.

## Pressure Policy

Pressure is diagnostic-only. The reported `p_zero_mean_l2` compares zero-mean pressure fields, but it is not part of primary restart equivalence pass/fail.

## Output Fields

`BE2_periodic_restart_equivalence_test` returns:

```text
q_l2
v_l2
combined_qv_l2
p_zero_mean_l2
final_step_full
final_step_restart
uninterrupted_success
split_success
restart_success
success
reason
tolerance
num_steps_total
split_step
pressure_diagnostic_only
runtime_total
```
