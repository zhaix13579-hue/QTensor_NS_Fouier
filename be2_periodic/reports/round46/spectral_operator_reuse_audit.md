# Round 46 Spectral Operator Reuse Audit

- `recommendation`: safe_to_cache_constant_spectral_operators
- `grid_size`: [16 16]

## Cacheable Items

- kx
- ky
- KX
- KY
- K2
- dx
- dy
- x
- y
- derivative_multipliers
- poisson_inverse_multiplier
- projection_multipliers

## Non-Cacheable Items

- closure_results_depending_on_qbar
- chemical_potential_depending_on_q
- mobility_depending_on_q
- N_depending_on_q
- M4_depending_on_q
- Q4_depending_on_q
- Newton_or_JVP_result_vectors
- GMRES_Krylov_vectors
- line_search_candidate_states

## State-Dependent Items

- closure_results_depending_on_qbar
- chemical_potential_depending_on_q
- mobility_depending_on_q
- N_depending_on_q
- M4_depending_on_q
- Q4_depending_on_q

## Safety Notes

- constant spectral arrays are grid-parameter dependent only
- state-dependent closure and mobility objects are not cache-safe
- safe cache must be invalidated if Nx, Ny, Lx, or Ly changes
