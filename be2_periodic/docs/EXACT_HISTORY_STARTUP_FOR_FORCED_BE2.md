# Exact History Startup For Forced BE2

Round 30 deliberately uses exact manufactured history instead of self-reference
or FFT startup:

```text
q_prev = q_exact(t0 - dt)
q_cur  = q_exact(t0)
v_prev = v_exact(t0 - dt)
v_cur  = v_exact(t0)
p_cur  = p_exact(t0)
```

This isolates the full BE2 time discretization and continuous forcing map.  It
does not replace the Round 28/29 FFT startup for ordinary convergence smoke
experiments.

The exact-history helper checks:

```text
q admissibility
qbar projection_count = 0
div(v_exact) near roundoff
p_exact zero mean
finite field values
```

Only lightweight diagnostics are stored.  Closure blocks are recomputed by the
residual layer and are not saved in the trajectory result.
