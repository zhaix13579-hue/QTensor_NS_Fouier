# JVP And GMRES Timing Policy

The analytic JVP path is wrapped at the function-handle boundary. The wrapper calls the existing analytic JVP apply function and records elapsed time and call count.

GMRES timing is diagnostic. Operator apply calls are counted through the wrapped JVP handle. The report may include GMRES solve-level metadata, but no Krylov vectors or dense JVP matrices are exported.

The timing layer must not introduce a residual-differencing production matvec or alter any analytic JVP formula.
