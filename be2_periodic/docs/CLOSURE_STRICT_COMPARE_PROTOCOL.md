# Closure Strict Compare Protocol

Round 36 adds deterministic pointwise closure audits:

```text
near_isotropic
small_uniaxial
biaxial_small
moderate_admissible
near_boundary_admissible
```

The audit compares BE2 closure output against the MATLAB `M4tensor_Q` path for:

```text
a
M
M_inv
m4P
Q4
objective value
BFGS iteration count
final gradient norm
```

Default smoke acceptance:

```text
max closure block rel_l2 <= 1e-7
```

Strict diagnostic target:

```text
max closure block rel_l2 <= 1e-10
```

Strict mode is for testing and diagnostics only.  It tightens BFGS tolerance
and increases the iteration cap, but it does not replace the production
closure path used by PDE routines.
