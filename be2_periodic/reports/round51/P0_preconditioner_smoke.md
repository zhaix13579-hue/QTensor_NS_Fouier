# Round 51 P0 右预条件 GMRES smoke

P0 是近似右预条件器；GMRES operator 仍是原 exact analytic JVP。

- `success`: 0
- `reason`: P0_not_equivalent_enough_for_smoke
- `gmres_iterations_without_prec`: 4
- `gmres_iterations_with_prec`: 13
- `linear_residual_without_prec`: 6.088223401409956e-13
- `linear_residual_with_prec`: 0.0002779945959017298
- `newton_residual_after_step_without_prec`: 1.508771746303524e-10
- `newton_residual_after_step_with_prec`: 0.0002779947829611086
- `runtime_without_prec`: 0.2894757916666666
- `runtime_with_prec`: 0.6496118749999999
- `prec_setup_time`: 0.001636333333333333
- `prec_apply_time`: 0.01489679166666667
- `preconditioner_replaces_jvp`: 0
- `production_validated`: false
- `pressure_diagnostic_only`: true
