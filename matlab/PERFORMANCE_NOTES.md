# Performance optimization notes

This fast branch keeps the same mathematical discretization and changes only implementation details and default diagnostics.

## Main changes

1. `Quasi_entropy2_Flag.m` no longer assembles two large sparse matrices and calls `chol`; it now uses pointwise Sylvester positive-definiteness tests for `Q+I/3` and `I/3-Q/2`.
2. `Jacobi_G*.m` uses `Quasi_entropy2_dec2_block5.m`, so the Hessian of `Xi_2` is stored as local 5-by-5 blocks and multiplied by `BE_block5_matvec` instead of assembling a global sparse matrix.
3. `BE_block5_fields*.m` caches the 25 scalar closure fields and their spatial derivatives by `B.id`, avoiding repeated FFT/LGL differentiation of fixed closure blocks inside GMRES.
4. The main scripts call `BE_eigenframe_from_state.m`, which avoids allocating the unused `Q2tensor` cell array.
5. Long-run diagnostics are throttled by `energy_stride`, `eigen_diagnostic_stride`, `print_stride`, and `save_state_stride`. Set these to `1` for full diagnostics; set `save_state_stride=0` to disable full-state storage.
6. GMRES output is quiet by default through `solver_opts.verbose=false`. Restarted GMRES can be enabled with, for example, `solver_opts.gmres_restart=40`.

## Recommended first test

Use a short run first:

```matlab
n = 16; ntime = 20; energy_stride = 1; eigen_diagnostic_stride = 1;
```

Then increase `n` and `ntime` after confirming that the energy/eigenvalue diagnostics look reasonable.

## Accuracy controls

The time-discrete scheme is unchanged. The only accuracy-affecting defaults are solver tolerances and diagnostic stride. For stricter nonlinear solves, set

```matlab
solver_opts.newton_rel_tol = 1e-10;
solver_opts.gmres_tol = 1e-10;
```

and set diagnostic strides to `1` if you need every time step recorded.
