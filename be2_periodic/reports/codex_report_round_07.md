# Codex Report Round 07

## 1. Modified Files

No pre-existing source, test, documentation, fixture, or legacy MATLAB files
were modified.  Round 07 added new diagnostics, utilities, fixtures, tests,
and documentation.

## 2. Added Files

- `be2_periodic/docs/RESIDUAL_REGRESSION_SPEC.md`
- `be2_periodic/docs/STEPPER_INTERFACE_PLAN.md`
- `be2_periodic/src/diagnostics/BE2_residual_component_norms.m`
- `be2_periodic/src/diagnostics/BE2_compare_residuals.m`
- `be2_periodic/src/utils/BE2_make_deterministic_fields.m`
- `be2_periodic/src/utils/BE2_make_residual_regression_case.m`
- `be2_periodic/tests/fixtures/BE2_residual_regression_case_v1.mat`
- `be2_periodic/tests/fixtures/BE2_residual_projection_stress_case_v1.mat`
- `be2_periodic/tests/test_BE2_residual_regression_fixture.m`
- `be2_periodic/tests/test_BE2_residual_projection_stress_fixture.m`
- `be2_periodic/tests/test_BE2_residual_component_norms.m`
- `be2_periodic/tests/test_BE2_residual_parameter_sensitivity.m`
- `be2_periodic/reports/codex_report_round_07.md`

## 3. Fixture File Sizes

- `BE2_residual_regression_case_v1.mat`: `11943` bytes
- `BE2_residual_projection_stress_case_v1.mat`: `3303` bytes

Both are below the requested 100 KB limit.

## 4. Baseline Fixture Residual Norms

Baseline fixture: `baseline_smooth`, `Nx=Ny=8`, `radau_nq=3`.

- `expected_R_norm`: `0.1066587477391005`
- `expected_RQ_norm`: `0.006903763716263886`
- `expected_Rv_norm`: `0.1064350812271173`
- `expected_projection_count`: `0`
- `expected_max_projection_correction`: `3.469446951953614e-18`

## 5. Projection Stress Diagnostics

Projection fixture: `projection_stress`, `Nx=Ny=4`, `radau_nq=3`.

- `expected_R_norm`: `4.729539653669177`
- `expected_RQ_norm`: `4.729212512956592`
- `expected_Rv_norm`: `0.05562681838775686`
- projection count: `16`
- max projection correction: `0.18`
- `qbar_raw` reconstruction error: `0`
- `qbar_proj - qbar_raw` infinity norm: `0.27`
- Q-epsilon admissibility error: `0`

This confirms closure uses projected `qbar_proj`, while `qbar_raw` remains
available and is not overwritten.

## 6. Regression Fixture Compare Errors

`test_BE2_residual_regression_fixture` passed:

- `R` absolute error: `0`
- `R` relative error: `0`
- `RQ` absolute error: `0`
- `RQ` relative error: `0`
- `Rv` absolute error: `0`
- `Rv` relative error: `0`
- residual norm error: `0`

`test_BE2_residual_projection_stress_fixture` passed:

- `R` absolute error: `0`
- `R` relative error: `0`
- `RQ` relative error: `0`
- `Rv` relative error: `0`
- projection diagnostics matched the fixture exactly within tolerance.

The comparison tolerances are absolute `1e-11` and relative `1e-10`.

## 7. Component Norm Diagnostics

`BE2_residual_component_norms` maps fields as follows:

- `Q_advection_norm`: `terms.Q.adv_new`, `terms.Q.adv_cur`
- `Q_Iplus_norm`: `terms.Q.M_Iplus`
- `Q_kappaN_norm`: `terms.Q.KN_new`, `terms.Q.KN_cur`
- `V_advection_norm`: `terms.V.adv_new`, `terms.V.adv_cur`
- `V_pressure_norm`: `terms.V.gradp`
- `V_viscous_norm`: `terms.V.visc_new`, `terms.V.visc_cur`
- `V_divNmu_norm`: `terms.V.divN_Iplus`, `terms.V.divN_mu_minus`
- `V_divKM4_norm`: `terms.V.divKM4_new`, `terms.V.divKM4_cur`
- `V_gradQmu_norm`: `terms.V.gradQ_Iplus`, `terms.V.gradQ_mu_minus`

`test_BE2_residual_component_norms` passed.  Smooth baseline diagnostics:

- `R_norm`: `0.1066587477391005`
- `RQ_norm`: `0.006903763716263886`
- `Rv_norm`: `0.1064350812271173`
- `Q_advection_norm`: `0.003189184904164508`
- `Q_Iplus_norm`: `2.482525968683158`
- `Q_kappaN_norm`: `0.2857313012035658`
- `V_advection_norm`: `0.02538025955411093`
- `V_pressure_norm`: `0.503312506450655`
- `V_viscous_norm`: `1.415891804565571`
- `V_divNmu_norm`: `0.1385547327288809`
- `V_divKM4_norm`: `0.1436658644925765`
- `V_gradQmu_norm`: `0.009416542325699667`

Zero-velocity diagnostics:

- `zero_Q_advection_norm`: `0`
- `zero_V_advection_norm`: `0`
- `zero_V_pressure_norm`: `0`
- `zero_V_viscous_norm`: `0`
- `zero_V_divKM4_norm`: `0`

## 8. Parameter Sensitivity

`test_BE2_residual_parameter_sensitivity` passed.  Relative residual changes
from the baseline fixture:

- `dt`: `0.001096983109585022`
- `c`: `6.584199832886623e-05`
- `eta`: `0.0006705969480405534`
- `rho_s`: `0.02134892565132196`
- `zeta`: `3.435818060029357e-05`

All changed residuals were finite and detectably different from the baseline.

## 9. Forbidden File Audit

- No files under `matlab/` were modified.
- No production files containing `solver`, `stepper`, `newton`, `gmres`, or
  `picard` were added under `be2_periodic/src`.
- No coupled JVP or finite-difference JVP was added.
- No complete time stepper or operator splitting routine was added.
- No Dirichlet/LGL second-order implementation was added.
- No q/v shape convention or coupled unknown ordering was changed.

The search for finite-difference and Legendre/LGL derivative references in
`be2_periodic/src` only found pre-existing Round 02 comments:

- `BE2_Dmu_plus_jvp.m`: comment says no finite-difference implementation.
- `BE2_Iplus_radau_periodic_jvp.m`: comment says no finite-difference
  implementation.

No new production finite-difference path or Legendre/LGL derivative call was
introduced.

## 10. Uncertainties

The `.mat` fixtures were generated from the currently passing residual
implementation.  They intentionally freeze behavior, including closure/BFGS
output, for this local MATLAB environment.  If future cross-platform runs
show tiny closure differences, the current regression tolerances may need a
documented adjustment, but no such adjustment was needed in this run.

## 11. Next Round Suggestions

- Add a compact residual-state serialization helper if solver tests need many
  fixtures.
- Keep the residual fixtures unchanged while adding Picard/Newton code, so
  solver work cannot silently alter residual assembly.
- Before implementing a coupled JVP, add one solver-independent directional
  audit fixture that reuses these fixed residual inputs.

## Full Test Result

Executed:

```matlab
startup_be2
run_all_tests_be2
```

Result: all `40` BE2 tests passed.
