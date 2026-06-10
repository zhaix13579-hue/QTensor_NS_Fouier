# Constant Spectral Cache Use Policy

`BE2_apply_constant_spectral_cache` provides unified access to constant periodic spectral data.

## Allowed Entries

- `kx`, `ky`
- `KX`, `KY`
- `K2`
- `dx`, `dy`
- `x`, `y`
- derivative multipliers
- Poisson inverse multiplier
- projection multipliers
- grid metadata

## Excluded Entries

- qbar-dependent closure data
- q-dependent chemical potential
- q-dependent mobility
- q-dependent `N`, `M4`, `Q4`
- Newton/JVP result vectors
- GMRES Krylov vectors
- line-search candidate states

## Invalidation

Invalidate when any of these change:

```text
Nx, Ny, Lx, Ly, dt, rho_s
```

The cache is a prototype and remains default-off.
