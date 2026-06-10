# Newton-Local JVP Coefficient Cache Policy

`BE2_make_newton_local_jvp_cache` stores Newton-linearization-local metadata and
pointwise coefficient blocks. The dependency hash includes the current Newton
base vector, step cache hash, grid, and parameters.

Allowed cached data:

- pointwise block coefficients;
- shape metadata;
- dependency/invalidation metadata.

Forbidden cached data:

- `JVP(dU)` results;
- GMRES Krylov vectors;
- line-search candidate residuals;
- preconditioned vectors.

The cache is invalidated whenever the Newton base state changes.
