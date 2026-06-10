# Periodic BE2 Round 43 Evidence Update

The periodic BE2 solver remains a production-candidate workflow with L2 manufactured verification, MATLAB BFGS+LineSearch closure, bounded n8/n16/n32 evidence, restart-chain, stress-matrix, and extended bounded long-run evidence. It remains not fully production-validated because true long-time, true large-grid, broad parameter, and Dirichlet/LGL validations remain outside the completed scope.

Pressure is diagnostic-only.

- `n8_extended_long_run_status`: extended_bounded_long_run_passed
- `n16_bounded_long_run_status`: completed
- `n32_archive_status`: completed
- `n32_capped_extended_status`: completed
- `cross_grid_trend_status`: cross_grid_diagnostics_stable_in_bounded_runs
- `production_candidate_periodic_solver`: 1
- `production_validated`: 0
- `pressure_diagnostic_only`: 1

## Limitations

- Cross-grid diagnostics are not a spatial convergence experiment.
- True long-time validation remains outside this update.
- True large-grid validation remains outside this update.
- Broad parameter validation remains outside this update.
- Dirichlet/LGL validation remains outside this update.
