# Spatial Error Contamination Check

Round 31 includes an experiment-only spatial diagnostic to help interpret
ntime-doubling results.  The check runs the same final time and `ntime` on a
small list of spatial grids, typically

```text
n = 15, 31
```

with optional extension to

```text
n = 15, 31, 63
```

For spatial comparisons only, the finer-grid final state is periodically
interpolated onto the coarser grid before computing diagnostic differences.
This interpolation is not used by the adjacent ntime self-convergence metric,
which requires identical spatial grids and fails on mismatches.

Conclusions are limited to:

```text
space_error_small_for_n31
space_error_visible_at_n31
need_n63_confirmation
unresolved
```

This check is diagnostic.  It is not a production spatial convergence runner.
