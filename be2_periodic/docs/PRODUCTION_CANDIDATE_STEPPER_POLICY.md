# Production-Candidate Stepper Policy

Status: production-candidate periodic stepper. It is not yet a fully production-validated solver.

`BE2_step_periodic_second_order` is a thin integration wrapper. It must not duplicate or alter the second-order residual, analytic JVP, Newton/GMRES proposal, closure minimization, or pressure projection formulas.

## Required Inputs

The stepper expects a second-order history:

```matlab
state_old.q_prev
state_old.q_cur
state_old.v_prev
state_old.v_cur
state_old.p_cur
state_old.t_cur
state_old.step
```

## Required Flow

The wrapper records closure diagnostics from the frozen residual context, calls `BE2_step2_newton_smoke` with options mapped by `BE2_make_periodic_solver_options`, then attaches production-candidate step metadata:

```text
second-order history
  -> qbar and closure diagnostics from existing residual context
  -> existing Newton/GMRES second-order step
  -> second-order pressure projection inside the existing step
  -> pressure zero-mean normalization
  -> normalized step_info
```

## Guardrails

- The analytic JVP flag must remain true for accepted steps.
- `used_second_order_projection` must be true for accepted second-order steps.
- q admissibility and residual-decrease line searches remain the existing Newton path policy.
- Pressure remains diagnostic-only.
- A failed step must return `success = false` and a reason; it must not fake success.
