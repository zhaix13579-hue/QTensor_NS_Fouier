# Forced Residual Wrapper Policy

Round 25 forced residual helpers are experiment-only.

Allowed:

- `BE2_residual_coupled_forced_experiment`
- `BE2_make_forced_jvp_operator_experiment`
- `BE2_newton_smoke_solve_forced_experiment`
- `BE2_step2_forced_manufactured_smoke`
- `BE2_forced_manufactured_accuracy_experiment`

Required policy:

- Do not modify `BE2_residual_coupled_second_order_periodic`.
- Do not modify Round 10/11 analytic JVP formulas.
- Do not use residual differencing or finite-difference matvecs.
- The forced operator matvec must call the original analytic JVP.
- The forcing is stored only in experiment structs and wrappers.
- No production stepper, production Newton-GMRES solver, or production
  trajectory runner may be introduced by this framework.

