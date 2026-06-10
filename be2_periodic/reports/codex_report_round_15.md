# Codex Report Round 15

## 1. Modified Files

No existing source, test, fixture, or legacy MATLAB files were modified in
Round 15.  This round added diagnostics, tests, documentation, and this
report.

## 2. Added Files

- `be2_periodic/docs/SCALING_AWARE_GMRES_DIAGNOSTICS_SPEC.md`
- `be2_periodic/src/diagnostics/BE2_estimate_qv_block_scales.m`
- `be2_periodic/src/diagnostics/BE2_make_scaled_jvp_operator_diagnostic.m`
- `be2_periodic/src/diagnostics/BE2_compare_unscaled_scaled_gmres.m`
- `be2_periodic/src/diagnostics/BE2_scaling_diagnostics_summary.m`
- `be2_periodic/tests/test_BE2_estimate_qv_block_scales.m`
- `be2_periodic/tests/test_BE2_scaled_jvp_operator_diagnostic.m`
- `be2_periodic/tests/test_BE2_compare_unscaled_scaled_gmres_smooth.m`
- `be2_periodic/tests/test_BE2_compare_unscaled_scaled_gmres_projection_stress.m`
- `be2_periodic/tests/test_BE2_scaling_diagnostics_no_formula_change.m`
- `be2_periodic/tests/test_BE2_scaling_no_fd_no_stepper.m`
- `be2_periodic/reports/codex_report_round_15.md`

## 3. q/v Block Scaling Estimate

`BE2_estimate_qv_block_scales(op, opts)` samples deterministic q-only and
v-only directions through the Round 11 analytic matrix-free operator.  It
records q/v block response norms:

```text
q_to_q, q_to_v, v_to_q, v_to_v.
```

The manual diagnostic scales are:

```text
q_col = max(q_to_q, q_to_v)
v_col = max(v_to_q, v_to_v)
q_row = max(q_to_q, v_to_q)
v_row = max(q_to_v, v_to_v)

q_scale     = sqrt(v_col / q_col)
v_scale     = sqrt(q_col / v_col)
res_q_scale = sqrt(v_row / q_row)
res_v_scale = sqrt(q_row / v_row)
```

This is only a scale diagnostic.  It does not modify the operator, residual,
JVP, GMRES wrapper, or Newton smoke solver.

`test_BE2_estimate_qv_block_scales` passed:

- `q_scale`: `1.072200637339021`
- `v_scale`: `0.9326612624310611`
- `res_q_scale`: `1.072200637339021`
- `res_v_scale`: `0.9326612624310611`
- `q_to_q_response_norm`: `1.0004443255511`
- `q_to_v_response_norm`: `0.0001480210317525525`
- `v_to_q_response_norm`: `1.40501407266585e-05`
- `v_to_v_response_norm`: `1.150125009676152`
- operator mutation error: `0`

## 4. Scaled Diagnostic Operator

`BE2_make_scaled_jvp_operator_diagnostic(op, scales, opts)` constructs:

```text
scaled_op.apply(y) = Sr * J * Sx * y
deltaU = Sx * y
scaled_rhs = Sr * rhs
```

`scaled_op.apply` calls `BE2_apply_jvp_operator_periodic`, which applies the
stored analytic `op.apply`.

`test_BE2_scaled_jvp_operator_diagnostic` passed:

- apply relative error versus manual block scaling: `0`
- rhs relative error: `0`
- `deltaU_norm`: `1.011114295557717`
- scaled apply norm: `1.084588115176504`

## 5. Smooth GMRES Comparison

`test_BE2_compare_unscaled_scaled_gmres_smooth` passed on a `4 x 4`,
`dt=1e-5` smooth case:

- unscaled flag: `0`
- unscaled relres: `2.857607603864209e-09`
- unscaled explicit linear residual ratio:
  `2.857607603864209e-09`
- scaled flag: `0`
- scaled relres: `3.367884811982792e-09`
- scaled explicit linear residual ratio:
  `3.33929233431147e-09`
- scaled/unscaled ratio: `1.168562237095079`
- `q_scale`: `1.04878565547213`
- `v_scale`: `0.9534836739827752`
- `res_q_scale`: `1.04878565547213`
- `res_v_scale`: `0.9534836739827752`
- recommendation: `scaled_comparable`
- base q distance to lower bound: `0.3103815007091529`
- q close-to-boundary flag: `false`

Both unscaled and scaled systems reduce the explicit original linear residual.
Scaled GMRES is comparable but not better on this small smooth case.

## 6. Projection-Stress GMRES Comparison

`test_BE2_compare_unscaled_scaled_gmres_projection_stress` passed using the
Round 07 projection-stress fixture:

- closure projection count: `16`
- qbar raw mutation error: `0`
- unscaled flag: `0`
- unscaled relres: `2.866646608766843e-07`
- unscaled explicit linear residual ratio:
  `2.866646608766843e-07`
- scaled flag: `0`
- scaled relres: `6.556696294209811e-07`
- scaled explicit linear residual ratio:
  `6.449251127965456e-07`
- scaled/unscaled ratio: `2.249754506970693`
- `q_scale`: `0.804466887728449`
- `v_scale`: `1.243059242405455`
- `res_q_scale`: `0.804466887728449`
- `res_v_scale`: `1.243059242405455`
- recommendation: `scaled_comparable`
- base unknown q distance to lower bound: `0.3100424564455617`
- base unknown q distance to upper bound: `0.6470610371620071`
- q close-to-boundary flag: `false`

Scaled GMRES is worse than unscaled in this small projection-stress linear
solve, but still reduces the explicit original linear residual and remains
well within the diagnostic threshold.  The projection policy remains
unchanged: closure uses projected qbar while raw qbar is not overwritten.

## 7. q Margin Diagnostics

Round 15 GMRES comparisons report the margin of the linear-solve base unknown
q.  These base q fields are not close to the physical boundary:

- smooth base lower distance: `0.3103815007091529`
- projection-stress base lower distance: `0.3100424564455617`

The Round 14 projection-stress Newton smoke diagnostic remains the guard for
the near-boundary accepted nonlinear iterate:

- final min lambda: `-0.3327391817026057`
- final distance to lower bound: `0.0005941516307275685`
- close-to-boundary flag: `true`

## 8. Residual/JVP Formula Change Audit

`test_BE2_scaling_diagnostics_no_formula_change` passed:

- original JVP mutation error after scaling diagnostics: `0`
- stored residual mutation error: `0`
- qbar raw mutation error: `0`
- coupled residual regression relative error: `0`
- operator/direct JVP relative error: `0`
- scaled explicit linear residual ratio in the audit case:
  `8.248575044429075e-09`

No residual or analytic JVP formula was changed.

## 9. No-FD / No-Stepper Audit

`test_BE2_scaling_no_fd_no_stepper` passed:

- forbidden numerical matvec pattern hit count: `0`
- forbidden production stepper/trajectory file count: `0`
- scaled diagnostic operator uses `BE2_apply_jvp_operator_periodic`
- comparison code uses the residual already stored in `op`

Additional shell audit found no forbidden numerical-differencing patterns in:

- `be2_periodic/src/diagnostics`
- `be2_periodic/src/jvp`
- `be2_periodic/src/residual`
- `be2_periodic/src/solver`

## 10. Forbidden File Audit

- No production time stepper was added.
- No trajectory runner was added.
- Pressure projection was not connected to Newton smoke.
- Round 04/05/06 residual formulas were not modified.
- Round 10/11 analytic JVP formulas were not modified.
- Round 07/09/14 fixtures were not modified.  Current fixture hashes:
  - `BE2_coupled_directional_audit_case_v1.mat`:
    `80bb3e6973f7d11d833592a7049abcaa0d72145db6e3c0f3174eeff61a0055a7`
  - `BE2_picard_smoke_diagnostics_case_v1.mat`:
    `a305d560778ffb0a7ea2e81abec6491e212c601b88e60c52dbfaa84058b0e3df`
  - `BE2_residual_projection_stress_case_v1.mat`:
    `76f416e2b720c9ef1c518a6abb2b06823ec35c1411245c4d8e268a30d26ac8ad`
  - `BE2_residual_regression_case_v1.mat`:
    `ced39508124b5528a059ec7e68fbe41a2c8191cb079ecc51e292b738a6a5e2ca`
  - `BE2_newton_smoke_diagnostics_case_v1.mat`:
    `de422ab9e40896ff91b0d568c8faf1beafa26567a3de9bbd3ecc2ee47f7cf451`
  - `BE2_newton_projection_stress_diagnostics_case_v1.mat`:
    `320ef92c04d982360af68d376b740d413a0e572ce0afe594b46a539b9564b457`
- No files under `matlab/` were modified.
- No Dirichlet/LGL second-order path was added.
- q/v shape convention and coupled unknown packing order were not changed.

## 11. Full Test Result

Executed:

```matlab
startup_be2
run_all_tests_be2
```

Result: all `81` BE2 tests passed.

## 12. Uncertainties

The manual q/v block scaling did not improve the tested small cases.  It was
comparable and safe, which is still useful diagnostic information before
designing a real preconditioner.

The current scale estimate uses deterministic probes, not a spectral or
Krylov-based condition estimate.

## 13. Next Round Suggestions

- Add optional row/column scaling variants and compare them with the current
  symmetric q/v block heuristic.
- Record GMRES residual histories in a compact fixture if future changes need
  a regression guard.
- Keep scaling as diagnostics-only until a production solver design is
  explicitly requested.
