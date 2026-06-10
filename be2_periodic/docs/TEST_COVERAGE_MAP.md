# Test Coverage Map

This map summarizes current `test_BE2_*.m` coverage by risk area.

| Risk Area | Representative Tests |
| --- | --- |
| Fourier derivative | `test_BE2_periodic_derivatives`, `test_BE2_pressure_gradient_periodic`, divergence-related tests |
| Poisson sign | `test_BE2_periodic_poisson_solve` |
| pressure projection | `test_BE2_projection_second_order`, Newton/Picard smoke step projection tests |
| Radau endpoint | `test_BE2_radau01_rule`, `test_BE2_Iplus_radau` |
| Q-epsilon seven-region projection | `test_BE2_project_lambda_qepsilon`, `test_BE2_project_Qfield_qepsilon` |
| qbar extrapolation | `test_BE2_compute_qbar`, `test_BE2_Q_residual_context` |
| vbar extrapolation | `test_BE2_compute_vbar` |
| chemistry JVP | `test_BE2_Dmu_plus_jvp_direct`, `test_BE2_c24_nonzero_sensitivity` |
| Iplus JVP | `test_BE2_Iplus_radau_jvp`, `test_BE2_jvp_Iplus_periodic` |
| closure wrapper | `test_BE2_closure_from_qbar_periodic`, `test_BE2_closure_projection_policy` |
| Q residual | `test_BE2_residual_Q_second_order_smoke`, zero-velocity Q tests |
| momentum residual | `test_BE2_residual_momentum_second_order_smoke`, zero-term momentum tests |
| coupled residual | split consistency, zero-velocity coupled case, no-mutation tests |
| residual fixtures | baseline and projection-stress residual fixture tests |
| analytic coupled JVP | Q/momentum/coupled frozen-context JVP tests |
| matrix-free GMRES | JVP operator linearity, direct consistency, GMRES smoke tests |
| Newton proposal | one-shot smooth and projection-stress proposal tests |
| Newton smoke loop | smooth convergence, projection-stress, monitor tests |
| Newton smoke stepper | one-step, projection, state shift, short-run smoke tests |
| Picard vs Newton comparison | Round 17 comparison fixture and diagnostics tests |
| no-FD audits | directional, JVP, operator, proposal, smoke-step, and scaling audits |
| no-production-stepper audits | no-stepper/no-trajectory guardrail tests |

## Coverage Summary

The current test suite covers residuals, analytic JVPs, matrix-free operator behavior, smoke nonlinear solves, pressure projection, q admissibility, fixture stability, and file-level guardrails.

Remaining production gaps are not unit-test gaps alone. They require broader case families, convergence experiments, failure-handling policy, performance profiling, and a separate production API.
