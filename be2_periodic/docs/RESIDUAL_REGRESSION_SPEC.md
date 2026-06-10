# Residual Regression Spec

Round 07 freezes the current periodic second-order coupled residual behavior
with deterministic fixtures.  It does not implement a Picard solver,
Newton-GMRES, JVP solver, complete time stepper, operator splitting, or any
Dirichlet/LGL second-order path.

## Deterministic Inputs

`BE2_make_deterministic_fields(ops, params, opts, seed)` creates smooth
periodic fields without reading or changing MATLAB's global random state.
The fields are analytic trigonometric functions whose phase depends on
`seed`.

Returned fields include:

- `q_prev`
- `q_cur`
- `q_new`
- `v_prev`
- `v_cur`
- `v_tilde_new`
- `p_cur`
- `U_new_vec`

The baseline q fields are small near-isotropic perturbations and should not
trigger Q-epsilon projection.  The projection stress fixture intentionally
uses a mildly inadmissible `qbar_raw` to exercise the closure projection
policy.

## Fixture Cases

`BE2_make_residual_regression_case(case_name, opts)` supports:

- `baseline_smooth`: `Nx=Ny=8`, smooth admissible fields, `radau_nq=3`.
- `projection_stress`: `Nx=Ny=4`, inadmissible `qbar_raw` that triggers
  Q-epsilon projection, `radau_nq=3`.

The saved `.mat` fixtures contain fixed inputs and fixed expected outputs:

- `version`
- `case_name`
- `Nx`, `Ny`
- `params`
- `opts_relevant`
- `q_prev`, `q_cur`
- `v_prev`, `v_cur`
- `p_cur`
- `U_new_vec`
- `expected_R`, `expected_RQ`, `expected_Rv`
- expected residual norms
- expected projection diagnostics
- expected Radau quadrature count

Regression tests load the `.mat` files and compare against the saved expected
values.  They do not recompute expected values from the generator.

## Component Norm Diagnostics

`BE2_residual_component_norms(R, terms, ops, params, opts)` reads the coupled
residual and terms struct and reports top-level residual norms plus grouped
local-term norms.  The field mapping is:

- `Q_advection_norm`: `terms.Q.adv_new`, `terms.Q.adv_cur`
- `Q_Iplus_norm`: `terms.Q.M_Iplus`
- `Q_kappaN_norm`: `terms.Q.KN_new`, `terms.Q.KN_cur`
- `V_advection_norm`: `terms.V.adv_new`, `terms.V.adv_cur`
- `V_pressure_norm`: `terms.V.gradp`
- `V_viscous_norm`: `terms.V.visc_new`, `terms.V.visc_cur`
- `V_divNmu_norm`: `terms.V.divN_Iplus`, `terms.V.divN_mu_minus`
- `V_divKM4_norm`: `terms.V.divKM4_new`, `terms.V.divKM4_cur`
- `V_gradQmu_norm`: `terms.V.gradQ_Iplus`, `terms.V.gradQ_mu_minus`
