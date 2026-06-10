# Round 17 Smoke Stepper Comparison

## Scope

Round 17 freezes one Newton smoke step summary fixture and compares the Picard
and Newton smoke steppers on the same small input.

This round does not add a production stepper, trajectory runner, long
simulation, Dirichlet/LGL second-order path, or any residual/JVP formula
change.

## Newton Step Summary Fixture

`BE2_make_newton_step_summary_case("newton_step_summary_v1", opts)` runs one
Newton smoke step and stores high-level diagnostics only:

- residual norms and reduction ratio;
- accepted Newton alpha history;
- GMRES relres;
- projection divergence before/after;
- pressure mean;
- q eigenvalue margins;
- q admissibility and boundary warning flag;
- state shift status;
- stable fixture id.

No full trajectory is saved.

## Step Summary Diagnostics

`BE2_step_summary_fixture(state_new, step_info, ops, params, opts)` extracts a
stable scalar summary from a smoke stepper output.  It supports both Picard and
Newton smoke steppers.

## Picard vs Newton Comparison

`BE2_compare_picard_newton_step_diagnostics(...)` calls

```matlab
BE2_step2_picard_smoke(...)
BE2_step2_newton_smoke(...)
```

on the same input and compares:

- residual reduction;
- iteration counts;
- q admissibility;
- projection divergence;
- pressure mean;
- Newton analytic-JVP and GMRES diagnostics.

The comparison is diagnostic-only and does not alter either stepper.

## Guardrails

Round 17 keeps:

- Round 04/05/06 residual formulas unchanged;
- Round 10/11 analytic JVP formulas unchanged;
- existing fixtures unchanged;
- q/v shape and unknown packing order unchanged.
