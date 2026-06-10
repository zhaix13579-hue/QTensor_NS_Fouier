# Newton GMRES Preconditioner Candidate Family

Round 52 records a default-off family of approximate right preconditioners for
the Newton linear system. The exact analytic JVP remains the GMRES operator.

Implemented smoke candidates:

- `none`: unpreconditioned baseline.
- `P0_old`: Round 51 spectral-local P0 negative-result baseline.
- `P0s_spectral_only`: q/v scaled spectral block diagonal baseline.
- `P0s_diag`: scaled spectral plus local Q diagonal.
- `P0s_block`: scaled spectral plus pointwise Q 5-by-5 block Jacobi.
- `P2_projection_velocity`: projection-aware velocity block audit.
- `P3_additive_spectral_local`: additive spectral inverse plus local Q block
  smoother.

Design-only candidates:

- `P1_upper_rough`
- `P1_lower_rough`

The helper `BE2_preconditioner_smoke_matrix_round52` classifies each candidate
against the unpreconditioned baseline.
