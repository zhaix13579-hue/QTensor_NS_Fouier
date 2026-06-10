# Multi-Round Artifact Status Reader

Status: Round 42 saved-artifact reader for the production-candidate periodic BE2 workflow. This is not a fully production-validated solver.

`BE2_periodic_multi_round_status_from_artifacts` reads saved MAT, CSV, and Markdown artifacts from recent rounds. It is intended to summarize evidence without rerunning the solver.

Default sources include:

- `reports/periodic_solver_runs/*.mat`;
- `reports/round*_results.mat`;
- `reports/long_run/*.csv`;
- `reports/round42/*.csv`;
- `reports/bounded_smoke/*.csv`;
- saved periodic status and robustness Markdown reports.

The reader preserves `production_validated = false` and `pressure_diagnostic_only = true`.
