# Round 48 Newton GMRES Preconditioner Design

- `recommended_first_prototype`: right_preconditioned_GMRES_with_block_diagonal_spectral_local_P0
- `preconditioner_default_enabled`: 0
- `approximate_preconditioner_only`: 1

## Block Structure

- U = [q1..q5, v1..v3]
- J = [Jqq Jqv; Jvq Jvv]
- pressure is handled by projection diagnostics outside U

## Candidates

- `P0_block_diagonal_spectral_local`: P_Q plus P_v with Fourier constant part and local block Jacobi
- `P1_block_triangular`: P0 plus one approximate Q-v or v-Q coupling block
- `P2_projection_aware_velocity`: projected spectral Stokes or Helmholtz velocity inverse

## Setup Apply Reuse Strategy

- `run_constant`: spectral wave numbers, derivative multipliers, projection multipliers
- `step_local`: qbar closure blocks, old-state derivatives, forcing at the step midpoint
- `newton_local`: local tensor block coefficients, block Jacobi diagonal approximations
- `gmres_matvec`: direction fields, FFT temporaries, packed output buffer
