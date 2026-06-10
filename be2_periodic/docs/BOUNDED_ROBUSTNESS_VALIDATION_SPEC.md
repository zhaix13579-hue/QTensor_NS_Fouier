# Bounded Robustness Validation Spec

Status: Round 40 bounded robustness smoke coverage for the production-candidate periodic BE2 workflow. This is not a fully production-validated solver.

## Scope

Round 40 checks workflow robustness without changing residual, JVP, startup, closure, or projection formulas.

Included:

- repeated save/load/restart chains;
- compact parameter sweep;
- closure/Newton stress smoke cases;
- saved-artifact status regeneration;
- optional manual `n=32` smoke helper.

Excluded:

- long-time validation;
- true large-grid validation;
- broad parameter validation;
- Dirichlet/LGL validation.

Pressure remains diagnostic-only and is not part of primary q/v pass/fail.
