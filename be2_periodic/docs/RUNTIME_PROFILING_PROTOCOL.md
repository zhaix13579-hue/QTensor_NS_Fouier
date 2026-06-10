# Runtime Profiling Protocol

Round 44 profiling is passive diagnostics for the periodic BE2 production-candidate solver.

It does not change:

- second-order residual formulas
- analytic JVP formulas
- startup residual/JVP formulas
- closure BFGS + LineSearch mathematics
- q admissibility thresholds
- pressure projection

`BE2_periodic_runtime_timer` records outer stage timings. In Round 44 the reliable split is `startup_total`, `step_total`, `inner_solver_total`, `diagnostics_total`, `export_total`, and `run_total`. Fine-grained closure/JVP/GMRES timing remains approximate unless a later round adds passive instrumentation inside those routines.

Pressure remains diagnostic-only and `production_validated` remains false.
