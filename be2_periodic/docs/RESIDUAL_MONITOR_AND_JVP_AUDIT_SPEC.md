# Residual Monitor And JVP Audit Spec

Round 09 adds solver-independent diagnostics and fixed audit fixtures.  It
does not implement Newton-GMRES, a production coupled JVP, finite-difference
matvecs, new residual formulas, or any Dirichlet/LGL second-order path.

## Residual Monitor

The monitor API is:

```matlab
mon = BE2_residual_monitor_init(opts)
mon = BE2_residual_monitor_update(mon, iter, R, terms, alpha, q_adm_info, extra)
summary = BE2_residual_monitor_summary(mon)
```

Recorded fields:

- `iterations`
- `residual_norms`
- `relative_residuals`
- `RQ_norms`
- `Rv_norms`
- `alpha_history`
- `projection_count_history`
- `max_projection_correction_history`
- `q_min_lambda_history`
- `q_max_lambda_history`
- `q_num_violations_history`
- `div_before_projection_history`
- `div_after_projection_history`
- `nonfinite_residual_history`
- `reason`
- `converged`

The monitor is not tied to Picard.  Future Newton code can pass the same
residual vector, terms struct, q admissibility diagnostics, and extra scalar
diagnostics.

## Picard Diagnostics Fixture

`BE2_make_solver_diagnostic_case("picard_smoke_v1", opts)` builds a small
`4 x 4`, `dt=1e-5` Picard smoke case and stores scalar diagnostics only:

- initial and final residual norm
- residual reduction ratio
- iterations and convergence flag
- minimum accepted alpha
- final q eigenvalue range
- pressure projection divergence before/after
- pressure mean

The fixture does not save a full trajectory.

## Directional Audit Fixture

`BE2_make_directional_audit_case("coupled_residual_direction_v1", opts)`
stores fixed coupled-residual inputs and a fixed direction `dU`.  It also
stores centered-difference directional derivatives for

```text
eps = [1e-4, 3e-5, 1e-5, 3e-6].
```

The centered-difference audit is:

```text
Jfd(eps) = (R(U_base + eps*dU) - R(U_base - eps*dU)) / (2*eps).
```

This centered difference appears only in tests and fixture-generation
utilities.  It is not a production JVP and is not used as a solver matvec.

The direction is normalized and checked so `q_base +/- eps*dq` remains
physically admissible for every fixture epsilon.
