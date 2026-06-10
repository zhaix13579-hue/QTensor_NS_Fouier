# Closure Production Vs Test Mode

Production mode:

```matlab
opts.closure_mode = "production";
```

Production defaults match the MATLAB reference:

```text
TOL = 1e-6
max_iteration = 100
```

Strict diagnostic mode:

```matlab
opts.closure_mode = "strict_test";
```

Strict mode defaults:

```text
TOL = 1e-10
max_iteration = 300
```

Strict mode is not used by default and is not a PDE production default.  It is
only for pointwise closure comparison and diagnostics.  It must not be used to
hide or change the production closure behavior.
