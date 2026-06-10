# Codex Report Round 25

## Scope

Round 25 implemented an experiment-only forced coupled manufactured framework.
It constructs independent smooth Q/v/p exact fields, evaluates the existing
unforced BE2 coupled residual at the exact state, and defines a forced residual

```text
R_forced(U) = R_unforced(U) - R_unforced(U_exact).
```

The forcing is independent of `U`, so the forced matrix-free operator uses the
existing analytic coupled JVP.  This round does not modify production residuals,
JVP formulas, fixtures, production steppers, production runners, or legacy
MATLAB code.

## Modified Files

No existing residual, JVP, solver, fixture, or legacy MATLAB files were
modified.

## New Files

- `be2_periodic/docs/FORCED_COUPLED_MANUFACTURED_EXPERIMENT_SPEC.md`
- `be2_periodic/docs/MANUFACTURED_QV_EXACT_FIELDS_SPEC.md`
- `be2_periodic/docs/FORCED_RESIDUAL_WRAPPER_POLICY.md`
- `be2_periodic/src/experiments/BE2_manufactured_qv_solution.m`
- `be2_periodic/src/experiments/BE2_evaluate_manufactured_forcing.m`
- `be2_periodic/src/experiments/BE2_residual_coupled_forced_experiment.m`
- `be2_periodic/src/experiments/BE2_make_forced_jvp_operator_experiment.m`
- `be2_periodic/src/experiments/BE2_newton_smoke_solve_forced_experiment.m`
- `be2_periodic/src/experiments/BE2_step2_forced_manufactured_smoke.m`
- `be2_periodic/src/experiments/BE2_forced_manufactured_accuracy_experiment.m`
- `be2_periodic/src/experiments/BE2_forced_manufactured_report_summary.m`
- `be2_periodic/tests/test_BE2_manufactured_qv_solution.m`
- `be2_periodic/tests/test_BE2_evaluate_manufactured_forcing.m`
- `be2_periodic/tests/test_BE2_residual_coupled_forced_experiment.m`
- `be2_periodic/tests/test_BE2_forced_jvp_operator_experiment.m`
- `be2_periodic/tests/test_BE2_step2_forced_manufactured_smoke.m`
- `be2_periodic/tests/test_BE2_forced_manufactured_accuracy_experiment.m`
- `be2_periodic/tests/test_BE2_round25_no_production_runner.m`

## Manufactured Q/V/P Exact Fields

The Q field uses the existing five-component trace-free convention:

```text
q1 = a*cos(omega_q*t)*sin(x)*sin(y)
q2 = 0.8*a*sin(omega_q*t)*cos(x)*sin(y)
q3 = 0.6*a*cos(omega_q*t)*sin(x)*cos(y)
q4 = 0.5*a*sin(omega_q*t)*cos(x)*cos(y)
q5 = 0.4*a*cos(omega_q*t)*sin(2*x)*sin(y)
```

Default `a = 1.2e-2`, keeping Q safely inside the physical eigenvalue bounds.

Velocity and pressure reuse the Round 24 manufactured pressure-correction
fields:

```text
psi = A*cos(omega*t)*sin(x)*sin(y)
v1 = d_y psi
v2 = -d_x psi
v3 = A3*sin(omega*t)*sin(y)*cos(x)
p  = Ap*sin(omega*t)*cos(y)*sin(x), zero mean
```

Exact field diagnostics from `test_BE2_manufactured_qv_solution`:

- `q_min_lambda = -6.727422391566728e-03`
- `q_max_lambda = 6.727422391566728e-03`
- `q_distance_to_lower = 3.266059109417666e-01`
- `q_distance_to_upper = 6.599392442750999e-01`
- `div_v_l2 = 1.791262201614764e-17`
- `pressure_mean = 2.032879073410320e-20`

## Forcing Evaluation Method

For a step from `tn` to `tn+dt`, Round 25 constructs:

```text
q_prev = q_exact(tn-dt)
q_cur  = q_exact(tn)
q_new  = q_exact(tn+dt)
v_prev = v_exact(tn-dt)
v_cur  = v_exact(tn)
p_cur  = p_exact(tn)
```

The exact temporary velocity is reconstructed from the pressure correction:

```text
v_tilde_exact =
    v_exact(tn+dt)
    + dt/(2*rho_s) * grad(p_exact(tn+dt) - p_exact(tn)).
```

Then

```text
U_exact = pack(q_new, v_tilde_exact)
forcing.R = BE2_residual_coupled_second_order_periodic(U_exact, exact history)
```

No production residual formula is changed; the forced wrapper only subtracts
`forcing.R`.

Forcing diagnostics from `test_BE2_evaluate_manufactured_forcing`:

- `forcing_R_norm = 2.872818608452981e-04`
- `forced_exact_norm = 0`
- `projection_v_l2 = 1.622748178747357e-18`
- `projection_p_zero_mean_l2 = 1.170201142955401e-14`
- `q_distance_to_lower = 3.253333593433192e-01`

## Forced Residual Exact-State Test

`BE2_residual_coupled_forced_experiment` computes:

```text
R_forced = R_unforced - forcing.R
```

At `U_exact`, the forced residual is exactly zero in the tested case:

- `algebra_inf = 0`
- `forced_norm = 0`
- `forcing_norm = 2.872818608452981e-04`
- `unforced_norm = 2.872818608452981e-04`

## Forced JVP Operator Check

`BE2_make_forced_jvp_operator_experiment` stores the forced base residual, but
its `apply(dU)` uses `BE2_jvp_residual_coupled_second_order_periodic` directly.
Because the forcing is independent of `U`, this is the exact derivative of the
forced residual.

Operator diagnostics:

- `R_base_inf = 0`
- `J_apply_inf = 0`
- `exact_R_base_norm = 0`
- `perturbed_R_base_norm = 1.051796797666353e-07`

This confirms the forced operator uses the original analytic JVP and does not
change the JVP formula.

## Forced Manufactured Step Diagnostics

`BE2_step2_forced_manufactured_smoke` starts from a small deterministic
perturbation of `U_exact`, solves the forced residual with the experiment-only
Newton smoke loop, unpacks `q_new, v_tilde_new`, and applies the existing
second-order pressure projection.

Single-step diagnostics:

- `initial_residual_norm = 1.051796797666353e-07`
- `final_residual_norm = 3.934195423230977e-17`
- `residual_reduction_ratio = 3.740451988406764e-10`
- `q_l2 = 2.945032924207510e-19`
- `v_l2 = 3.830413229966639e-18`
- `vtilde_l2 = 4.479226394517150e-18`
- `p_zero_mean_l2 = 1.922940822065147e-14`
- `gradp_l2 = 1.798699038844099e-14`
- `div_after_projection = 4.849326199813682e-18`
- `q_distance_to_lower = 3.253333593433192e-01`
- `used_analytic_jvp = true`

## Accuracy Experiment

Default smoke settings:

- `Nx = Ny = 4`
- `T = 2.0e-3`
- `dt_list = [1.0e-3, 5.0e-4, 2.5e-4]`
- one exact-history forced manufactured step per `dt`

Errors:

```text
q_l2 =
  [4.5834119e-19, 1.7378428e-19, 3.1987288e-19]

v_l2 =
  [4.3288949e-18, 4.7643335e-18, 4.3223622e-18]

vtilde_l2 =
  [4.0132284e-18, 4.4792272e-18, 4.0061867e-18]

p_zero_mean_l2 =
  [5.8413567e-15, 1.1681051e-14, 2.3389505e-14]

gradp_l2 =
  [4.7500601e-15, 9.5048646e-15, 1.9029281e-14]
```

Observed order arrays are numerically meaningless because the primary q/v
errors are at roundoff:

```text
q_orders      = [ 1.3991244, -0.88020112]
v_orders      = [-0.13827564, 0.14045446]
vtilde_orders = [-0.15848656, 0.16102017]
```

Experiment classification:

- `solver_success = [true, true, true]`
- `is_roundoff_limited = true`
- `is_informative = false`
- notes: `forced manufactured exact solution recovered to solver/roundoff level; temporal order is not informative`

## Solver Diagnostics By dt

```text
dt=1.0e-3:
  iterations = 1
  initial_residual = 1.0537445223033516e-07
  final_residual   = 2.8116507747956247e-17
  reduction_ratio  = 2.6682471085588311e-10
  gmres_relres     = 2.0467472488008185e-11

dt=5.0e-4:
  iterations = 1
  initial_residual = 1.0517967979538464e-07
  final_residual   = 3.1072280414688229e-17
  reduction_ratio  = 2.9542094514012488e-10
  gmres_relres     = 3.9687582071286465e-12

dt=2.5e-4:
  iterations = 1
  initial_residual = 1.0508233797967556e-07
  final_residual   = 2.7902776430096335e-17
  reduction_ratio  = 2.6553250495333606e-10
  gmres_relres     = 9.0273115368873640e-13
```

## Q Margin And Divergence

The forced manufactured experiment kept Q safely admissible and projected
velocity divergence at roundoff:

- `min_q_distance_to_lower = 3.2533337957328878e-01`
- `max_div_after_projection = 4.8493579120901198e-18`

## No-Production Audit

Round 25 audit results:

- `checked_new_file_count = 8`
- `production_stepper_file_count = 0`
- `production_solver_file_count = 0`
- `trajectory_runner_file_count = 0`
- `forbidden_matvec_hit_count = 0`
- `dirichlet_second_order_file_count = 0`
- `legendre_derivative_hit_count = 0`
- `residual_mutation_inf = 0`
- `jvp_mutation_inf = 0`
- `legacy_recent_file_count = 0`

Independent shell audits also found:

- no forbidden production runner/stepper files,
- no forbidden residual-differencing matvec patterns in checked source paths,
- no Legendre/LGL second-order calls in `be2_periodic/src`,
- no recent changes under `matlab/`.

Existing fixture hashes remained unchanged.

## Forbidden File Status

No Round 04/05/06 residual formulas were changed.  No Round 10/11 analytic JVP
formulas were changed.  Existing fixtures were not rewritten.  The legacy
`../matlab` first-order code was not modified.

## Test Results

Command run:

```matlab
startup_be2
run_all_tests_be2
```

Result:

- `133` BE2 tests run.
- `133` passed.
- `0` failed.

New Round 25 tests passed:

- `test_BE2_manufactured_qv_solution`
- `test_BE2_evaluate_manufactured_forcing`
- `test_BE2_residual_coupled_forced_experiment`
- `test_BE2_forced_jvp_operator_experiment`
- `test_BE2_step2_forced_manufactured_smoke`
- `test_BE2_forced_manufactured_accuracy_experiment`
- `test_BE2_round25_no_production_runner`

## Uncertainties

- The current forcing is a discrete residual forcing.  It makes the exact
  manufactured state a root of the forced discrete equation, so q/v errors
  recover to solver or roundoff level.  This validates the wrapper/JVP/solver
  path, but it does not measure temporal truncation order.
- A production-grade second-order claim still requires a continuous
  manufactured forcing or another independent reference strategy that produces
  non-roundoff q/v errors.
- The current experiment is one-step and smoke-sized.  It deliberately avoids
  long trajectories and large grids.

## Next Recommended Actions

1. Add a continuous-time manufactured forcing variant, where forcing is derived
   analytically from the continuous target equations rather than from the
   discrete residual.
2. Keep the forced residual wrapper experiment-only and preserve the analytic
   JVP policy.
3. Use the current exact-root framework as a regression test for future forced
   manufactured experiments.
4. Once continuous forcing is available, run small-grid q/v temporal trend
   checks with pressure still reported separately from primary q/v metrics.
