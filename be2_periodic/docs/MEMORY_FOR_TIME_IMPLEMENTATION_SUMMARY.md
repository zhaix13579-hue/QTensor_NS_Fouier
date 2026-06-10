# Memory-For-Time Implementation Summary

Round 49 implements bounded, default-off memory-for-time prototypes:

- step-local residual context and closure cache;
- step-local qbar and old-state derivative cache;
- Newton-local pointwise JVP coefficient cache;
- GMRES shape-only buffers.

These caches reduce repeated construction or temporary allocation without
changing formulas. qbar-dependent closure data remains step-local. Newton-local
coefficient data remains tied to one linearization. GMRES buffers are shape-only
and never store Krylov vectors or matvec outputs across inputs.

The preconditioner remains deferred until these safer memory-for-time and
pointwise-apply paths are audited.
