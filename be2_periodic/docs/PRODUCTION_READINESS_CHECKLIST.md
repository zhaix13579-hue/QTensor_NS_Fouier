# Production Readiness Checklist

This checklist defines the minimum conditions before a periodic second-order production stepper should be implemented or used for time-convergence studies.

## Already Satisfied In Current Tests

- Residual regression fixtures are stable.
- Analytic coupled JVP matches directional audit fixtures.
- Matrix-free analytic JVP operator is linear and GMRES-callable.
- Pressure projection reduces divergence on small smoke steps.
- q admissibility line search is enabled in smoke solver paths.
- Projection-stress cases record q-margin warnings near the physical boundary.
- No finite-difference matvec audit passes for production directories.
- No legacy `../matlab/` modification audit passes.
- Smoke steppers are separated by name from future production steppers.

## Required Before Production Stepper

- Newton smoke solve must be validated on several smooth case families, not only one deterministic fixture.
- Projection-stress behavior must have a documented closure failure and q-margin escalation policy.
- Time second-order convergence experiment must pass against a controlled reference.
- Small-grid multi-step stability smoke must be broadened beyond 2-3 diagnostic steps.
- Production stepper must have independent naming and independent tests.
- Production nonlinear solver must have explicit convergence, rejection, restart, and failure semantics.
- Performance profiling must be completed for closure, residual, JVP, GMRES, and projection blocks.
- Solver diagnostics must distinguish nonlinear residual, linear residual, projection divergence, q margin, and runtime.
- Output/I/O strategy must avoid saving heavy closure blocks at every step by default.
- Restart/checkpoint policy must be specified before long runs.
- Parameter validation must be hardened for dt, material constants, closure options, and quadrature options.
- Production API must remain periodic-only until a separate Dirichlet/LGL second-order implementation exists.

## Stop Conditions

Do not promote smoke helpers to production if any of these hold:

- q becomes physically inadmissible and the line search cannot recover.
- residual decrease is accepted without a clear monotonic or Armijo-style condition.
- GMRES uses residual differencing rather than the analytic JVP operator.
- pressure projection fails to drive divergence below the configured tolerance.
- closure projection silently replaces `qbar_raw` rather than keeping raw and projected diagnostics separate.
