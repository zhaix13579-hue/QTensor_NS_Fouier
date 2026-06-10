# N16 Bounded Long-Run Protocol

Status: Round 43 `Nx = Ny = 16` bounded long-run protocol for the production-candidate periodic BE2 workflow. This is not a fully production-validated solver.

The formal archive target is `Nx = Ny = 16`, `num_steps = 32`, `output_stride = 4`, and a runtime cap. If the runtime cap is reached, the run must be reported as incomplete with `runtime_cap_reached`.

No q-admissibility, projection, Newton, GMRES, or closure thresholds are relaxed for this run.
