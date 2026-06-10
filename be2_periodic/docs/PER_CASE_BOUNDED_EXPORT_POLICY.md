# Per-Case Bounded Export Policy

Status: Round 39 per-case diagnostics export for bounded periodic smoke runs. This is not a fully production-validated solver.

## Purpose

Round 38 exposed a compact bounded suite summary. Round 39 adds per-case export files so each bounded smoke case can be inspected independently.

## Export Directory

Exports are written under:

```text
reports/bounded_smoke/
```

The default files are:

```text
case_A_history.csv
case_A_run_info.md
case_B_history.csv
case_B_run_info.md
case_C_history.csv
case_C_run_info.md
bounded_smoke_summary.csv
bounded_smoke_summary.md
```

## Summary Columns

The summary files include:

```text
case_name
Nx
Ny
num_steps
initial_case
success
reason
max_div_after_projection
min_q_margin
max_closure_iter
max_closure_grad_norm
closure_failure_count
newton_failure_count
runtime_total
threshold_pass
```

## Export Boundary

Pressure is diagnostic-only. Heavy closure blocks, dense operator state, and Krylov vectors are not exported.
