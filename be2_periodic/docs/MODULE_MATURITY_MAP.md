# Module Maturity Map

## Levels

- Level 0: experimental / exploratory
- Level 1: smoke-tested
- Level 2: regression-tested
- Level 3: solver-ready component
- Level 4: production-ready candidate
- Not implemented: intentionally absent from the current periodic second-order tree

## Current Map

| Module | Level | Notes |
| --- | ---: | --- |
| periodic Fourier operators | 3 | Derivative, gradient, divergence, Laplacian, and Poisson tests are stable. |
| Radau quadrature | 3 | Endpoint, weights, polynomial accuracy, Iplus, and JVP tests pass. |
| Q admissibility projection for qbar closure | 3 | Q-epsilon projection has seven-region and closure policy tests. |
| q-field physical admissibility line search | 3 | Used by smoke solvers to avoid direct q projection. |
| chemistry wrappers | 3 | `mu_plus`, `mu_minus`, and `Dmu_plus` JVP are tested, including `c24 != 0`. |
| Iplus and Iplus JVP | 2 | Regression and analytic JVP tests cover `nq=2,3,5`. |
| closure/mobility wrapper | 3 | Closure and mobility blocks are tested with projection diagnostics. |
| Q residual | 3 | Split, zero-velocity, and consistency tests pass. |
| momentum residual | 3 | Split, zero-term, and consistency tests pass. |
| coupled residual | 3 | Packed unknown convention and split consistency are fixed by tests. |
| frozen-context analytic coupled JVP | 3 | Matches directional audit fixtures and direct block JVP tests. |
| matrix-free JVP operator | 3 | Linearity, direct-JVP consistency, and GMRES smoke tests pass. |
| Picard smoke solver | 1 | Experimental smoke-only fixed-point iteration. Not a production solver. |
| Picard smoke stepper | 1 | Experimental smoke-only solve-then-project step. Not a production stepper. |
| Newton proposal once | 1 | Single correction proposal with GMRES and line search. Not a nonlinear driver. |
| Newton smoke solver | 1 | Bounded smoke loop for small cases. Not a production Newton-GMRES solver. |
| Newton smoke stepper | 1 | Smoke-only step interface for small tests. Not a production stepper. |
| residual fixtures | 2 | Baseline and projection-stress residual fixtures are frozen. |
| Newton/Picard smoke step fixtures | 2 | High-level diagnostics are frozen without full trajectories. |
| scaling diagnostics | 0 | Diagnostic-only q/v block scaling exploration. Not connected to default solver paths. |
| production stepper API draft | 0 | Documentation-only. No production implementation exists. |
| Dirichlet/LGL second-order version | Not implemented | Periodic-only work is in scope. |
| production trajectory runner | Not implemented | Long-run or trajectory APIs are intentionally absent. |

## Production Candidate Status

No module is marked Level 4 yet. The residual and JVP stack is solver-ready, but production readiness still requires time-convergence experiments, broader nonlinear solve validation, failure-handling policy, performance profiling, and a production API implemented separately from smoke helpers.
