# N32 Capped Extended Smoke Protocol

Status: Round 43 `Nx = Ny = 32` capped extended smoke protocol for the production-candidate periodic BE2 workflow. This is not a fully production-validated solver.

The formal archive target is `Nx = Ny = 32`, `num_steps = 8`, `output_stride = 1`, and a runtime cap. The run is allowed to stop by cap, but it must report `runtime_cap_reached` explicitly and must not silently reduce to the previous 4-step archive case.

Pressure remains diagnostic-only and is not part of primary q/v acceptance.
