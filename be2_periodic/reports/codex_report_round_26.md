# Codex Report Round 26

## Scope

Round 26 added the first continuous-time manufactured forcing smoke experiment.
Unlike Round 25, the forcing is not defined as the discrete residual at the
exact state.  Instead, exact analytic Q/v/p fields define continuous forcing
sampled at the midpoint of each time step.

This round does not modify production residual formulas, production analytic
JVP formulas, fixtures, production steppers, production runners, or legacy
MATLAB code.

## Modified Files

No existing production residual, JVP, solver, fixture, or legacy MATLAB files
were modified.

## New Files

- `be2_periodic/docs/CONTINUOUS_MANUFACTURED_FORCING_SPEC.md`
- `be2_periodic/docs/FORCED_TIME_DISCRETIZATION_POLICY.md`
- `be2_periodic/docs/MANUFACTURED_FORCING_LIMITATIONS.md`
- `be2_periodic/src/experiments/BE2_manufactured_qv_time_derivatives.m`
- `be2_periodic/src/experiments/BE2_continuous_forcing_simplified_model.m`
- `be2_periodic/src/experiments/BE2_residual_coupled_continuous_forced_experiment.m`
- `be2_periodic/src/experiments/BE2_make_continuous_forced_jvp_operator_experiment.m`
- `be2_periodic/src/experiments/BE2_newton_smoke_solve_continuous_forced_experiment.m`
- `be2_periodic/src/experiments/BE2_step2_continuous_forced_manufactured_smoke.m`
- `be2_periodic/src/experiments/BE2_continuous_forced_accuracy_experiment.m`
- `be2_periodic/src/experiments/BE2_continuous_forced_report_summary.m`
- `be2_periodic/tests/test_BE2_manufactured_qv_time_derivatives.m`
- `be2_periodic/tests/test_BE2_continuous_forcing_simplified_model.m`
- `be2_periodic/tests/test_BE2_residual_coupled_continuous_forced_experiment.m`
- `be2_periodic/tests/test_BE2_continuous_forced_jvp_operator_experiment.m`
- `be2_periodic/tests/test_BE2_step2_continuous_forced_manufactured_smoke.m`
- `be2_periodic/tests/test_BE2_continuous_forced_accuracy_experiment.m`
- `be2_periodic/tests/test_BE2_round26_no_production_runner.m`

## Continuous Manufactured Forcing Model

The default Round 26 model is:

```text
continuous_forced_model = "velocity_pressure_only"
```

It is an experiment-only simplified model for isolating velocity time
discretization and pressure correction.  It is not the full BE2 coupled
closure/mobility/chemistry model.

Q uses the Round 25 smooth five-component field, and velocity/pressure reuse
the Round 24 manufactured streamfunction pressure-correction fields.

## Exact Time Derivatives

`BE2_manufactured_qv_time_derivatives` provides analytic time derivatives for
the exact Q/v/p fields:

- `q_t`
- `v_t`
- `p_t`
- optional `q_tt`, `v_tt`, `p_tt`

Test diagnostics:

- `q_t_relative_error = 4.897752405471315e-12`
- `v_t_relative_error = 3.598522847036554e-11`
- `p_t_relative_error = 1.642197448498310e-12`
- `q_distance_to_lower = 3.258377378672535e-01`
- `div_v_l2 = 9.905822655721191e-18`

The derivative checks use perturbations only in tests.  The experiment forcing
uses analytic derivatives.

## Forcing Formula

The velocity-pressure-only continuous target equation is:

```text
rho_s v_t + rho_s (v . grad) v =
    -grad(p) + eta div(kappa(v)+kappa(v)^T) + f_v
```

So:

```text
f_v =
    rho_s v_t
  + rho_s (v . grad) v
  + grad(p)
  - eta div(kappa(v)+kappa(v)^T)
```

For Q in this simplified model:

```text
f_Q = q_t
```

Forcing diagnostics:

- `f_Q_norm = 3.971244703400961e-02`
- `f_v_norm = 1.676529890936413e-01`
- `rho_v_t_norm = 1.667100232037657e-01`
- `gradp_norm = 4.942180885273310e-02`
- `viscous_norm = 2.240253223729058e-01`
- `div_v_l2 = 4.016012435416660e-18`
- `pressure_mean = -1.521464944296850e-20`

## Time Discretization Policy

Continuous forcing enters the simplified residual by midpoint time sampling:

```text
t_mid = t_n + dt/2
R_Q = q_new - q_cur - dt * f_Q(t_mid)
R_v = rho_s (v_tilde_new - v_cur)
    + dt rho_s vbar . grad((v_tilde_new + v_cur)/2)
    + dt grad(p_cur)
    - dt eta div(sym kappa((v_tilde_new + v_cur)/2))
    - dt f_v(t_mid)
```

After the smoke solve, the existing second-order pressure projection is applied.
Pressure remains a separate diagnostic and is not part of the primary q/v
conclusion.

## Continuous Forced Residual/JVP Wrapper

`BE2_residual_coupled_continuous_forced_experiment` is an independent
experiment-only simplified residual.  It does not call or modify the production
coupled residual.

`BE2_make_continuous_forced_jvp_operator_experiment` provides the exact analytic
JVP for the simplified residual:

```text
J_Q[dq] = dq
J_v[dv] = rho_s dv
        + 0.5 dt rho_s vbar . grad(dv)
        - 0.5 dt eta div(sym kappa(dv))
```

JVP diagnostics:

- `R_base_inf = 0`
- `J_relative_error = 1.381020251457176e-10`
- `R_base_norm = 1.186769212267605e-04`
- `used_analytic_jvp = true`

## Accuracy Experiment

Smoke settings:

- `model = velocity_pressure_only`
- `Nx = Ny = 4`
- `T = 4.0e-3`
- `dt_list = [1.0e-3, 5.0e-4, 2.5e-4]`
- step counts: `[4, 8, 16]`

Errors:

```text
q_l2 =
  [2.0727995e-12, 5.1819984e-13, 1.2954996e-13]

v_l2 =
  [4.5485782e-11, 1.1371448e-11, 2.8428661e-12]

vtilde_l2 =
  [4.8587583e-11, 1.1569902e-11, 2.8553412e-12]

p_zero_mean_l2 =
  [1.3948842e-10, 3.4876142e-11, 8.7274294e-12]

gradp_l2 =
  [1.3948842e-10, 3.4876142e-11, 8.7274294e-12]
```

Observed orders:

```text
q_orders      = [2.0000001, 2.0000001]
v_orders      = [1.9999996, 1.9999980]
vtilde_orders = [2.0702110, 2.0186416]
```

Experiment flags:

- `is_informative = true`
- `is_roundoff_limited = false`
- notes: `velocity_pressure_only continuous forced smoke shows promising velocity order; this is not a production-grade BE2 claim`

## Solver Diagnostics

```text
dt=1.0e-3:
  steps = 4
  final-step initial residual = 1.1869524204202627e-04
  final-step final residual   = 2.2950008859527279e-16
  final-step reduction ratio  = 1.9335239108743210e-12
  final-step gmres relres     = 1.9304780978177131e-12

dt=5.0e-4:
  steps = 8
  final-step initial residual = 5.9334506246494627e-05
  final-step final residual   = 1.6636606163695682e-17
  final-step reduction ratio  = 2.8038669597387173e-13
  final-step gmres relres     = 2.4129402287505664e-13

dt=2.5e-4:
  steps = 16
  final-step initial residual = 2.9663995039646596e-05
  final-step final residual   = 6.5456985191869512e-18
  final-step reduction ratio  = 2.2066139474600362e-13
  final-step gmres relres     = 3.0165299449029466e-14
```

## Divergence And Q Margin

- `max_div_after_projection = 5.564610712750263e-17`
- `min_q_distance_to_lower = 3.253333340558333e-01`

Q remains safely admissible and projected divergence is at roundoff for the
velocity-pressure-only smoke model.

## No-Production Audit

Round 26 audit results:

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
- no recent changes under `matlab/`,
- existing fixture hashes unchanged.

## Forbidden File Status

No Round 04/05/06 production residual formulas were changed.  No Round 10/11
production analytic JVP formulas were changed.  Existing fixtures were not
rewritten.  The legacy `../matlab` first-order code was not modified.

## Test Results

Command run:

```matlab
startup_be2
run_all_tests_be2
```

Result:

- `140` BE2 tests run.
- `140` passed.
- `0` failed.

New Round 26 tests passed:

- `test_BE2_manufactured_qv_time_derivatives`
- `test_BE2_continuous_forcing_simplified_model`
- `test_BE2_residual_coupled_continuous_forced_experiment`
- `test_BE2_continuous_forced_jvp_operator_experiment`
- `test_BE2_step2_continuous_forced_manufactured_smoke`
- `test_BE2_continuous_forced_accuracy_experiment`
- `test_BE2_round26_no_production_runner`

## Uncertainties

- This is a simplified `velocity_pressure_only` model.  It validates the
  velocity-pressure time discretization and pressure projection under continuous
  manufactured forcing, but it is not full BE2 continuous forcing.
- Closure, mobility, Iplus, M4, and full Q/momentum BE2 coupling remain outside
  this Round 26 model.
- The experiment is intentionally small-grid and short-time.

## Next Recommended Actions

1. Extend continuous manufactured forcing to a full BE2 experiment-only model
   that includes closure, mobility, Iplus, M4, and chemistry terms.
2. Keep pressure diagnostics separate from q/v primary metrics.
3. Add a comparison report between Round 25 discrete exact-root forcing and
   Round 26 continuous forcing so the different interpretations remain clear.
4. Only after the full BE2 continuous-forcing model passes should larger
   production-readiness convergence studies be considered.
