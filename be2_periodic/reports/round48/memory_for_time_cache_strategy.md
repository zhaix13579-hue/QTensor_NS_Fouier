# Round 48 Memory For Time Cache Strategy

Memory is treated as available; compute time is the bottleneck.

## Priority Candidates

- step-local closure block cache
- Newton-local pointwise coefficient cache
- global spectral multiplier cache
- shape-only GMRES buffers

## Step Local Cache Candidates

- qbar
- qbar admissibility projection result
- closure blocks M M_inv m4P Q4 B
- closure eigen data
- qbar derivatives
- old-state derivatives
- fixed forcing at midpoint

## Newton Local Cache Candidates

- pointwise local tensor coefficient blocks
- local reaction block approximations
- linearized mobility coefficients
- state-dependent residual context

## Preconditioner Reuse Strategy

- `run_constant`: spectral wave numbers, derivative multipliers, projection multipliers
- `step_local`: qbar closure blocks, old-state derivatives, forcing at the step midpoint
- `newton_local`: local tensor block coefficients, block Jacobi diagonal approximations
- `gmres_matvec`: direction fields, FFT temporaries, packed output buffer
