# Smoke Vs Production Boundary

## Smoke-Only Functions

The following functions are explicitly smoke-only:

- `BE2_picard_smoke_solve`
- `BE2_step2_picard_smoke`
- `BE2_newton_smoke_solve`
- `BE2_step2_newton_smoke`

They are allowed to exercise residuals, analytic JVPs, line search, GMRES wrappers, and pressure projection on small deterministic cases. They must not be described as production solvers or production steppers.

## Diagnostic-Only Functions

Diagnostics may call smoke helpers and analytic matrix-free operators, but they must not alter solver formulas or become default solver paths. This includes:

- residual monitors;
- residual and step summary fixtures;
- q-margin diagnostics;
- operator scaling diagnostics;
- Picard vs Newton smoke comparison diagnostics.

## Future Production Naming

Future production functions must use separate names, for example:

- `BE2_newton_gmres_solve_periodic`
- `BE2_step2_newton_periodic`
- `BE2_run_periodic_second_order_case`

These names are reserved for future work. They are not implemented in the current tree.

## Boundary Rules

- Smoke helpers may be used for small tests and fixture generation only.
- Production stepper code must not call smoke steppers as its core implementation.
- Production nonlinear solve must have its own convergence and failure policy.
- Production stepper tests must be independent from smoke-step tests.
- No production path may use finite-difference JVP or residual-differencing matvec.
- Dirichlet/LGL second-order work must live in a separate implementation path.
