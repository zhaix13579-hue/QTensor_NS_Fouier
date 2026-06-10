# JVP/GMRES Allocation Audit Protocol

Round 46 uses passive counters and shape-based estimates to audit the periodic BE2 analytic JVP / GMRES matvec path.

## Scope

- Count analytic JVP / GMRES operator calls.
- Estimate wrapper-side pack/unpack and temporary-array pressure.
- Identify repeated constant operator construction candidates.
- Identify q-dependent closure-block work that must not be cached globally.

## Guardrails

- Do not alter residual/JVP formulas.
- Do not introduce finite-difference JVP.
- Do not introduce residual-differencing matvec.
- Do not skip q admissibility checks.
- Do not skip pressure projection.
- Keep pressure diagnostic-only.
- Keep `production_validated = false`.

## Output Fields

The audit helper reports grid size, matvec call count, mean/max JVP apply time, estimated temporary-array count, pack/unpack count, repeated operator construction counters, safe candidates, and forbidden-candidate detection.

The audit is diagnostic. It is not a MATLAB memory-profiler replacement.
