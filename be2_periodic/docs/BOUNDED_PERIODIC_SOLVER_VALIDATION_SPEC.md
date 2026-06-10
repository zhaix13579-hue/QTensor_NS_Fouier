# Bounded Periodic Solver Validation Spec

Status: bounded production-candidate periodic BE2 solver workflow. It is not a fully production-validated solver.

Round 38 validation is intentionally bounded. The default suite runs small periodic cases only:

```text
case_A: Nx = Ny = 4, num_steps = 4, case_01_near_isotropic_smooth
case_B: Nx = Ny = 8, num_steps = 4, case_03_mixed_qv_smooth
case_C: Nx = Ny = 8, num_steps = 4, case_02_velocity_vortex_smooth
```

The suite checks solver success, finite final states, q margin, projected velocity divergence, closure failures, Newton failures, and residual-reduction diagnostics.

Allowed conclusions are:

```text
bounded_periodic_smoke_passed
bounded_periodic_smoke_failed
closure_failure_detected
newton_failure_detected
projection_threshold_exceeded
q_margin_threshold_exceeded
unresolved
```

The bounded suite is a reproducible smoke check of the production-candidate interface, not a long-time stability study, not a large-grid campaign, and not a production-grade validation claim.
