# Round 52 Preconditioner Smoke Matrix

| candidate | status | iter | linear residual | recommendation | reason |
| --- | --- | ---: | ---: | --- | --- |
| none | baseline | 4 | 6.088223401409956e-13 | comparison_baseline | unpreconditioned_GMRES_baseline |
| P0_old | implemented | 9 | 0.0001336490265734583 | reject_current_form | linear_residual_degraded |
| P0s_spectral_only | implemented | 9 | 0.0001336490265731474 | reject_current_form | linear_residual_degraded |
| P0s_diag | implemented | 9 | 0.0001336490860503986 | reject_current_form | linear_residual_degraded |
| P0s_block | implemented | 9 | 0.000133649086082763 | reject_current_form | linear_residual_degraded |
| P1_upper_rough | design_only | NaN | NaN | implement_only_after_coupling_and_projection_audit | candidate_design_recorded_no_apply_this_round |
| P1_lower_rough | design_only | NaN | NaN | implement_only_after_coupling_and_projection_audit | candidate_design_recorded_no_apply_this_round |
| P2_projection_velocity | implemented | 9 | 0.0001336490858415786 | reject_current_form | linear_residual_degraded |
| P3_additive_spectral_local | implemented | 9 | 0.0001336490890172134 | reject_current_form | linear_residual_degraded |
