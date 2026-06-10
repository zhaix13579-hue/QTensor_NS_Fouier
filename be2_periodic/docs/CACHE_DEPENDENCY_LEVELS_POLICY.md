# Cache Dependency Levels Policy

Cache candidates are grouped by dependency:

- global or run-constant: grid, parameters, and spectral multipliers;
- step-local: qbar, history fields, closure blocks, forcing, old-state terms;
- Newton-local: base-state linearization coefficients and local JVP blocks;
- GMRES direction data: direction fields and temporary buffers.

Direction-dependent JVP outputs are not reusable across different directions.
