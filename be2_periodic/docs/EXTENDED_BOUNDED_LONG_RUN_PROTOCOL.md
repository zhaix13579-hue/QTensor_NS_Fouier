# Extended Bounded Long-Run Protocol

Status: Round 42 extended bounded long-run protocol for the production-candidate periodic BE2 workflow. This is not a fully production-validated solver.

The extended helper runs `BE2_run_periodic_extended_bounded_long_case`, which reuses the Round 41 capped long-run workflow and maps the successful bounded result to `extended_bounded_long_run_passed`.

The formal target is `Nx = Ny = 8`, `num_steps = 32`, with a runtime cap and lightweight output. If a cap is reached, the result is incomplete and must carry `runtime_cap_reached`.

No residual, JVP, startup, or closure formula is changed by this protocol.
