# Performance Hotspot Report Spec

Round 44 hotspot reports rank likely runtime pressure points from bounded saved/profiled evidence.

Allowed evidence:

- outer wrapper runtime
- per-step runtime already collected in history
- startup timing
- diagnostics/export timing
- closure iteration counts
- GMRES iteration counts

The report must state profiling limitations when closure, residual assembly, JVP setup, GMRES, Newton, and projection are not fully separated.

Runtime scaling is bounded evidence only. It is not benchmark-stable production scaling.
