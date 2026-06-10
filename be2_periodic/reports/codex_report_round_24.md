# Codex Report Round 24

## Scope

Round 24 added an independent manufactured velocity / pressure-correction
accuracy framework.  The goal is to separate pressure-correction accuracy from
the self-reference Newton smoke convergence experiments.  This round does not
modify the BE2 residual, analytic JVP, fixtures, production solver paths, or
legacy MATLAB code.

## Modified Files

No existing residual, JVP, solver, fixture, or legacy MATLAB files were modified.

## New Files

- `be2_periodic/docs/MANUFACTURED_VELOCITY_ACCURACY_SPEC.md`
- `be2_periodic/docs/PRESSURE_CORRECTION_MANUFACTURED_TEST.md`
- `be2_periodic/docs/FORCING_BASED_COUPLED_ACCURACY_DESIGN.md`
- `be2_periodic/src/experiments/BE2_manufactured_velocity_solution.m`
- `be2_periodic/src/experiments/BE2_manufactured_velocity_error_norms.m`
- `be2_periodic/src/experiments/BE2_pressure_correction_manufactured_step.m`
- `be2_periodic/src/experiments/BE2_pressure_correction_accuracy_experiment.m`
- `be2_periodic/src/experiments/BE2_forcing_based_coupled_design_stub.m`
- `be2_periodic/tests/test_BE2_manufactured_velocity_solution.m`
- `be2_periodic/tests/test_BE2_pressure_correction_manufactured_step.m`
- `be2_periodic/tests/test_BE2_pressure_correction_accuracy_experiment.m`
- `be2_periodic/tests/test_BE2_forcing_based_coupled_design_stub.m`
- `be2_periodic/tests/test_BE2_round24_no_production_runner.m`

## Manufactured Velocity Solution

The exact manufactured fields are smooth, periodic, and divergence-free in the
in-plane velocity:

```text
psi(t,x,y) = A*cos(omega*t)*sin(x)*sin(y)
v1 = d_y psi = A*cos(omega*t)*cos(y)*sin(x)
v2 = -d_x psi = -A*cos(omega*t)*sin(y)*cos(x)
v3 = A3*sin(omega*t)*sin(y)*cos(x)
p  = Ap*sin(omega*t)*cos(y)*sin(x), then zero-mean projected
```

Default amplitudes are small: `A=0.07`, `A3=0.03`, `Ap=0.05`,
`omega=1.7`.  The pressure gradient is also supplied analytically and compared
with the spectral gradient.

Targeted test diagnostics:

- `div_v_l2 = 4.655486216935113e-17`
- `pressure_mean = 3.842040080944468e-20`
- `gradp_spectral_inf_error = 6.245004513516506e-17`

## Pressure-Correction Manufactured Derivation

The second-order pressure correction uses

```text
v^{n+1} = v_tilde^{n+1}
          - dt/(2*rho_s) * grad(p^{n+1} - p^n)
```

For exact manufactured data, Round 24 constructs

```text
v_tilde^{n+1} =
    v_exact(tn + dt)
    + dt/(2*rho_s) * grad(p_exact(tn + dt) - p_exact(tn))
```

Then `BE2_project_velocity_second_order(v_tilde, p_n, ops, params)` should
recover `v_exact(tn+dt)` and `p_exact(tn+dt)` up to gauge and spectral
roundoff.  This test is velocity-only plus pressure projection; it does not
exercise Q, closure, Newton solve, or the coupled BE2 residual.

Single-step targeted diagnostics:

- `v_l2 = 7.119937712255991e-18`
- `p_zero_mean_l2 = 1.198960704853796e-15`
- `gradp_l2 = 1.910857887536975e-15`
- `div_vtilde_l2 = 3.631334009527577e-06`
- `div_vprojected_l2 = 3.169507261827454e-17`
- `pressure_mean = -4.717245024626034e-20`
- `v3_change_norm = 0`

This confirms the pressure-correction factor and the projected velocity update
for controlled exact data.

## Accuracy Experiment Results

The pressure-correction accuracy experiment uses the independent manufactured
fields with:

- `Nx = Ny = 16`
- `dt_list = [1e-2, 5e-3, 2.5e-3, 1.25e-3]`
- `tn = 0.2`
- `rho_s = 1.1`

Observed errors:

```text
v_l2_errors =
  [7.1199377e-18, 6.7156334e-18, 6.1327268e-18, 7.3811403e-18]

p_zero_mean_l2_errors =
  [1.1989607e-15, 1.8533652e-15, 3.8058237e-15, 9.3733197e-15]

gradp_l2_errors =
  [1.9108579e-15, 3.6063970e-15, 6.4406177e-15, 1.5791930e-14]

max_div_vprojected_l2 = 3.281908111216432e-17
projection_exact_to_roundoff = true
```

The velocity errors are at roundoff, so temporal order estimates are not
informative.  The correct interpretation is
`non_informative_machine_precision_projection_exact`: the pressure-correction
formula itself does not show first-order contamination in this controlled test.
This is not a production-grade BE2 velocity convergence claim.

## Pressure And Gauge Diagnostics

Pressure is compared with gauge removed.  The manufactured pressure is
zero-mean, and the projected pressure remains zero-mean to roundoff.  The
pressure and pressure-gradient errors are also roundoff-level for this exact
projection setup.  As in Rounds 20-23, pressure is kept separate from the
primary velocity accuracy conclusion.

## Forcing-Based Coupled Manufactured Design

Round 24 added `BE2_forcing_based_coupled_design_stub`, a design-only structure.
The proposed full coupled manufactured workflow is:

1. Choose smooth periodic admissible `Q_exact(t,x,y)`.
2. Choose smooth divergence-free `v_exact(t,x,y)`.
3. Choose zero-mean `p_exact(t,x,y)`.
4. Construct exact histories at `n-1`, `n`, and `n+1`.
5. Evaluate `forcing_Q = R_Q(exact)`.
6. Evaluate `forcing_v = R_v(exact)`.
7. Add an experiment-only forced residual wrapper.
8. Solve only smoke-sized forced problems.
9. Compare q/v errors against exact fields.

The stub explicitly records:

- `status = design_stub_only`
- `production_runner = false`
- `modifies_residual_formula = false`

No coupled residual or analytic JVP formula was changed.

## No-Production Audit

Independent audit results:

- No production runner files found.
- No production stepper files found.
- No finite-difference or residual-differencing matvec hits in checked source
  paths.
- No `BE_legendre_derivatives` or `BE_legendre_operators` calls in
  `be2_periodic/src`.
- No recent modifications under `matlab/`.
- Existing fixture hashes are unchanged.

Forbidden production names checked include:

- `BE2_step2_newton.m`
- `BE2_step2_newton_periodic.m`
- `BE2_run_newton_trajectory.m`
- `BE2_time_integrator.m`
- `BE2_newton_gmres_solve.m`
- `BE2_newton_gmres_solve_periodic.m`
- `BE2_run_periodic_second_order_case.m`
- `BE2_run_trajectory.m`

## Forbidden File Status

No Round 04/05/06 residual formulas were changed.  No Round 10/11 analytic JVP
formulas were changed.  Existing fixtures were not rewritten.  The legacy
`../matlab` first-order code was not modified.

Fixture hashes observed:

```text
320ef92c04d982360af68d376b740d413a0e572ce0afe594b46a539b9564b457  BE2_newton_projection_stress_diagnostics_case_v1.mat
76f416e2b720c9ef1c518a6abb2b06823ec35c1411245c4d8e268a30d26ac8ad  BE2_residual_projection_stress_case_v1.mat
80bb3e6973f7d11d833592a7049abcaa0d72145db6e3c0f3174eeff61a0055a7  BE2_coupled_directional_audit_case_v1.mat
a07f7694633b8d60bdbc37c5f58896ad888bfa950650cbcc30465fbaac0a1ea6  BE2_newton_step_summary_case_v1.mat
a305d560778ffb0a7ea2e81abec6491e212c601b88e60c52dbfaa84058b0e3df  BE2_picard_smoke_diagnostics_case_v1.mat
ced39508124b5528a059ec7e68fbe41a2c8191cb079ecc51e292b738a6a5e2ca  BE2_residual_regression_case_v1.mat
de422ab9e40896ff91b0d568c8faf1beafa26567a3de9bbd3ecc2ee47f7cf451  BE2_newton_smoke_diagnostics_case_v1.mat
f2dece4dee4f6abf4e71486160f962ad39330861888ffe4fa6eae371f799d687  BE2_picard_newton_step_comparison_case_v1.mat
```

## Test Results

Command run:

```matlab
startup_be2
run_all_tests_be2
```

Result:

- `126` BE2 tests run.
- `126` passed.
- `0` failed.

Targeted Round 24 tests passed:

- `test_BE2_manufactured_velocity_solution`
- `test_BE2_pressure_correction_manufactured_step`
- `test_BE2_pressure_correction_accuracy_experiment`
- `test_BE2_forcing_based_coupled_design_stub`
- `test_BE2_round24_no_production_runner`

## Uncertainties

- This round only validates the pressure-correction step with independent exact
  data.  It does not prove full coupled BE2 velocity convergence.
- The remaining low observed velocity order in Newton smoke convergence may
  still come from coupled residual forcing balance, self-reference quality,
  solver tolerance interactions, or missing manufactured forcing.
- Full Q/v coupled manufactured accuracy still needs an experiment-only forced
  residual wrapper, without changing the production residual formulas.

## Next Recommended Actions

1. Implement the experiment-only forced residual wrapper described by
   `BE2_forcing_based_coupled_design_stub`.
2. Build a coupled manufactured solution with admissible `Q_exact`,
   divergence-free `v_exact`, and zero-mean `p_exact`.
3. Evaluate signed residual contributions at exact states before solving the
   forced smoke problem.
4. Use the independent forced manufactured reference to reassess velocity order
   without self-reference contamination.
