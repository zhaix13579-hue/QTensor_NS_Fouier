# Round 49 Safe Performance Implementation Protocol

Round 49 introduces default-off performance prototypes for the periodic BE2
production-candidate workflow. The prototypes reorganize evaluation and
allocation only; they do not change the second-order residual, analytic JVP,
startup formulas, closure BFGS/Wolfe LineSearch, pressure projection, or
solver tolerances.

Implemented opt-in flags:

- `use_closure_parfor`
- `use_step_local_closure_cache`
- `use_step_local_derivative_cache`
- `use_newton_local_jvp_cache`
- `use_pointwise_tensor_block_jvp`
- `use_gmres_shape_buffers`

Default policy:

- all Round 49 flags are false by default;
- `closure_parallel_backend` defaults to `"serial"`;
- `production_validated = false`;
- `pressure_diagnostic_only = true`.

Acceptance requires each enabled case to match the baseline final q/v state on
the bounded test problem and to keep pressure outside the primary q/v combined
norm.
