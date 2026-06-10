# Round 48 Redundant Computation Audit

| item | location | frequency | dependency | scope | recommendation | risk |
| --- | --- | --- | --- | --- | --- | --- |
| FFT derivative multipliers | src/ops/BE2_periodic_operators.m | once per run in current run wrapper | global_run_constant | run | cache_now_safe | low |
| projection and Poisson multipliers | src/projection, src/ops | once per ops object | global_run_constant | run | cache_now_safe | low |
| closure blocks from qbar | src/residual/BE2_make_Q_residual_context_periodic.m | rebuilt whenever residual or JVP context is rebuilt | step_local | time_step | precompute_step_local | stale qbar risk |
| M4tensor and Q4 local blocks | src/closure/BE2_closure_single_Qmat.m | rebuilt per grid point per closure context | step_local | time_step | precompute_step_local | stale qbar risk |
| qbar derivatives | src/residual/BE2_make_Q_residual_context_periodic.m | rebuilt with each context | step_local | time_step | precompute_step_local | qbar policy mismatch |
| old-state velocity derivatives | src/residual and src/jvp helpers | rebuilt in derivative helpers | step_local | time_step | precompute_step_local | medium |
| JVP pointwise tensor coefficients | src/jvp/BE2_jvp_residual_*_periodic.m | rebuilt across GMRES operator calls | newton_linearization | newton_iteration | precompute_newton_local | stale U_base risk |
| GMRES direction unpack temporaries | src/state and src/solver buffer helpers | allocated per operator call | gmres_matvec_variable | shape_only | use_shape_buffer_only | low |
| diagnostic full-field scans | src/diagnostics and src/solver/BE2_collect_step_diagnostics.m | multiple scans per step | step_local | time_step | precompute_step_local | low |
| line-search candidate residuals | src/solver/BE2_line_search_newton_proposal.m | candidate-dependent | candidate_state | exact_key_only | needs_dependency_audit | wrong state-key risk |
