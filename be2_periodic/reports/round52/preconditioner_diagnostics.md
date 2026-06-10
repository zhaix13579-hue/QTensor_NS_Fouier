# Round 52 Preconditioner Diagnostics

- candidate_name: P0_old
- status: implemented
- right_or_left: right
- variable_scaling: none
- q_block_model: Round51 spectral local scalar Helmholtz
- v_block_model: projected spectral Helmholtz
- coupling_model: ignored
- projection_handling: velocity projection inside P0 apply
- zero_mode_handling: preserve velocity zero mode before denom
- failure_mode: Round51 smoke increased iterations and worsened residual

Round 51 P0 failure hypotheses:
- q_v_scaling_mismatch
- missing_Q_local_stiffness
- missing_Q_v_coupling
- possible_velocity_projection_mismatch
- right_preconditioner_wrapping_may_be_unhelpful
- unpreconditioned_iteration_count_already_small

