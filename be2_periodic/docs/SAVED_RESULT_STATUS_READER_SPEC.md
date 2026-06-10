# Saved Result Status Reader Spec

Status: Round 40 saved-artifact status regeneration. This is not a solver rerun.

## Inputs

Supported artifact types:

```text
reports/periodic_solver_runs/*.mat
reports/bounded_smoke/*.csv
reports/bounded_smoke/*.md
```

## Output

`BE2_periodic_status_from_saved_results` returns:

```text
source_files
success_count
failure_count
max_div_after_projection
min_q_margin
closure_failure_count
newton_failure_count
production_candidate_periodic_solver
production_validated = false
pressure_diagnostic_only = true
```

It writes:

```text
reports/periodic_solver_status_from_saved_round40.md
```

Pressure remains diagnostic-only.
