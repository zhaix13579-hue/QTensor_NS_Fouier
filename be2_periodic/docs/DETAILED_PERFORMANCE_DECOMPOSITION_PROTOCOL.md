# Detailed Performance Decomposition Protocol

Round 48 decomposes runtime with passive timers only.  The audit must report
measured, coarse, partial, or unavailable status for each timing field.

Required fields include closure, pointwise closure solve, M4tensor/block
assembly, residual, JVP, GMRES, projection, diagnostics, and export time.
Subfields that are not instrumented must be marked as partial or unavailable.

This protocol does not change residual, JVP, startup, closure, projection, or
solver tolerances.
