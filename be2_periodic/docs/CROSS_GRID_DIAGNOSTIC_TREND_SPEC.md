# Cross-Grid Diagnostic Trend Spec

Status: Round 43 cross-grid diagnostics trend spec for bounded periodic BE2 runs. This is not a spatial convergence experiment.

The trend summary compares saved or newly generated bounded runs at n8, n16, and n32. It reports runtime, runtime per step, projection divergence, q-margin, closure iterations, closure gradient norm, Newton iterations, GMRES iterations, and failure counts.

The summary can conclude that bounded diagnostics are stable, capped, failed, or degraded, but it must not claim large-grid production validation.
