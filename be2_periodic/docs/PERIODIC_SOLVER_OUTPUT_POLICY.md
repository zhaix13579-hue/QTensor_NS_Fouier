# Periodic Solver Output Policy

Status: production-candidate periodic solver output. It is not yet a fully production-validated solver.

`BE2_save_periodic_run_lightweight` is the default output writer for short periodic runs. It writes one MAT file containing:

```text
saved_states_light
history
summary
public options
params summary
```

Each saved state stores only:

```text
q_cur
v_cur
p_cur
time
step
```

The default writer does not save:

```text
M
M_inv
N
M4
closure heavy blocks
JVP matrices
GMRES Krylov vectors
```

This keeps smoke-run outputs small and reproducible. If a future debug mode needs heavy closure or Krylov artifacts, it should use an explicit option and a separate output policy so the standard production-candidate path remains lightweight.
