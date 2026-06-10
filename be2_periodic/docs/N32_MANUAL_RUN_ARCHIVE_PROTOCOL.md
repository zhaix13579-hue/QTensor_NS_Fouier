# N32 Manual Run Archive Protocol

Status: Round 42 capped manual `n=32` archive protocol for the production-candidate periodic BE2 workflow. This is not a fully production-validated solver.

The archive helper runs `BE2_run_periodic_n32_archive_case` with an explicit runtime cap. The default formal archive case uses `Nx = Ny = 32`, `num_steps = 4`, `output_stride = 1`, and saves a lightweight restart-capable artifact.

Runtime caps are safety stops. A capped run must return `runtime_cap_reached` and must be reported as incomplete, not as a mathematical closure/Newton/projection failure.

Pressure remains diagnostic-only and does not enter primary q/v pass/fail metrics.
