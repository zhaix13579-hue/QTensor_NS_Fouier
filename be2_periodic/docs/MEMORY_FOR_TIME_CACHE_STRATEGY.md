# Memory For Time Cache Strategy

Current priority assumes memory is available and compute time is the bottleneck.

High-priority candidates:

- store closure blocks once per time step;
- store Newton-local pointwise JVP coefficient blocks once per Newton state;
- store spectral multipliers globally;
- store qbar and old-state derivative terms once per step;
- preallocate shape-only GMRES and pack/unpack buffers.

All state-dependent caches must have explicit invalidation rules.
