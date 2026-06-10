# Step-Local Closure Cache Policy

`BE2_make_step_local_cache` builds a step-local cache for the current history
state, grid, parameters, and qbar projection settings.

Cached objects include:

- qbar and projection diagnostics;
- closure blocks with `m4P`, `B`, and `Q4` aliases;
- q margin diagnostics;
- qbar derivatives;
- old-state derivatives;
- the exact residual context used by residual/JVP setup.

The cache dependency hash includes q/v history fields, pressure, grid shape,
domain size, parameters, and projection epsilon. `BE2_update_step_local_cache`
checks the dependency hash before rebuilding. `BE2_invalidate_step_local_cache`
marks cache state invalid at a step boundary or manual invalidation point.

The cache is not global and must not be reused across a changed qbar or changed
step dependency.
