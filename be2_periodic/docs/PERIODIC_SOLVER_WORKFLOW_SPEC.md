# Periodic Solver Workflow Spec

Status: production-candidate periodic solver interface. It is not yet a fully production-validated solver.

## Entry Point

The standard short periodic workflow is:

```matlab
opts = BE2_make_periodic_solver_options(...);
[result, run_info] = BE2_run_periodic_case(opts);
```

The runner builds periodic Fourier operators, default BE2 parameters, a smooth periodic initial state, then advances:

```text
initial state
  -> BE2_step1_full_parameter_startup_periodic
  -> repeated BE2_step_periodic_second_order
  -> diagnostics
  -> optional lightweight output
```

## Reused Numerical Components

Round 37 does not redefine the numerical formulas. The production-candidate interface calls the existing verified paths:

- full-parameter first-order startup via `BE2_step1_full_parameter_startup_periodic`
- second-order coupled residual through `BE2_step2_newton_smoke`
- analytic coupled JVP through the existing Newton/GMRES proposal path
- closure through `BE2_closure_from_qbar_periodic -> BE2_closure_single_Qmat -> M4tensor_Q -> bfgs -> LineSearch -> quasi_entropy4`
- second-order pressure projection through `BE2_project_velocity_second_order`

No finite-difference JVP or residual-differencing matvec is part of this workflow.

## Pressure Role

Pressure is diagnostic-only in this project policy. It is updated by the existing pressure projection and normalized to zero mean when `opts.pressure_zero_mean = true`, but pressure error is not part of any primary q/v combined pass/fail metric.

## Scope

The interface is intended for small periodic solver smoke runs and for assembling already-tested components into one callable workflow. It is not a large-run campaign, not a Dirichlet/LGL implementation, and not a claim that production-grade validation is complete.
