# Safe Cache And Preallocation Policy

Round 46 introduces a default-off cache/preallocation prototype for constant periodic BE2 data.

## Defaults

```text
use_safe_cache = false
use_preallocation_buffers = false
```

The production-candidate numerical path must remain unchanged by default.

## Allowed Cache Entries

- FFT wave-number arrays
- constant spectral derivative multipliers
- constant projection multipliers
- constant grid-size metadata
- shape-only packing buffers

## Forbidden Cache Entries

- closure results depending on `qbar`
- chemical potential depending on `q`
- mobility depending on `q`
- `N`, `M4`, or `Q4` depending on `q`
- Newton/JVP result vectors
- GMRES Krylov vectors
- line-search candidate states

## Invalidation Rule

Invalidate the cache when any of these change:

- `Nx`
- `Ny`
- `Lx`
- `Ly`
- `dt`
- `rho_s`

Future extensions may add more dependencies, but no state-dependent object may be cached without a separate proof and equivalence test.
