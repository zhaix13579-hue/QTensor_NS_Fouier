# Saved N32 Trend Reader Spec

`BE2_periodic_saved_n32_trend_reader` reads saved n32 artifacts and does not rerun the solver.

It can inspect:

- `reports/periodic_solver_runs/*n32*.mat`
- `reports/round42/*n32*.csv`
- `reports/round43/*n32*.csv`
- `reports/round44/*n32*.csv`

The reader reports run count, completed steps, runtime per step, projection divergence, q-margin, closure iterations, GMRES iterations, and closure/Newton failure totals.

Conclusions are limited to saved-artifact trend language and must not claim spatial convergence, long-time validation, or fully production-validated status.
