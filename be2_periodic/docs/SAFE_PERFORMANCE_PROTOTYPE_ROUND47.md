# Safe Performance Prototype Round 47

Round 47 adds default-off safe performance prototypes for the periodic BE2 production-candidate workflow.

## Default Status

```text
use_safe_performance_prototype = false
use_constant_spectral_cache = false
use_shape_only_buffers = false
use_batch_export = false
profile_jvp_component_terms = false
```

The default solver path remains unchanged.

## Guardrails

- Do not alter residual/JVP formulas.
- Do not alter startup formulas.
- Do not alter closure BFGS plus Wolfe LineSearch.
- Do not alter pressure projection.
- Do not cache q-dependent closure, mobility, or chemical-potential objects.
- Keep pressure diagnostic-only.
- Keep `production_validated = false`.
