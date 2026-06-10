# Codex Report Round 29

## Scope

Round 29 connects the Round 28 FFT first-order startup into convergence and
velocity smoke experiments, compares startup policies, and checks that Round 27
exact-state residual scaling is unchanged.  It does not modify second-order
residual/JVP formulas and does not add a production runner or production
stepper.

## Modified Files

- `be2_periodic/src/experiments/BE2_temporal_convergence_smoke_experiment_v2.m`
- `be2_periodic/src/experiments/BE2_temporal_convergence_velocity_diagnostics.m`
- `be2_periodic/src/experiments/BE2_compare_startup_policies_velocity.m`
- `be2_periodic/src/experiments/BE2_continuous_forced_accuracy_experiment.m`
- `be2_periodic/tests/test_BE2_temporal_convergence_smoke_experiment_v2.m`
- `be2_periodic/tests/test_BE2_compare_startup_policies_velocity.m`

No production residual, production JVP, fixture, production solver, production
stepper, trajectory runner, or legacy MATLAB file was modified.

## New Files

- `be2_periodic/docs/STARTUP_POLICY_IN_CONVERGENCE_EXPERIMENTS.md`
- `be2_periodic/docs/FFT_STARTUP_VELOCITY_ORDER_COMPARISON.md`
- `be2_periodic/docs/STARTUP_PARAMETER_COMPATIBILITY_AUDIT.md`
- `be2_periodic/src/experiments/BE2_apply_startup_policy.m`
- `be2_periodic/src/experiments/BE2_compare_startup_policies_convergence.m`
- `be2_periodic/src/experiments/BE2_velocity_convergence_with_fft_startup.m`
- `be2_periodic/src/experiments/BE2_startup_parameter_compatibility_audit.m`
- `be2_periodic/src/experiments/BE2_round29_report_summary.m`
- `be2_periodic/tests/test_BE2_apply_startup_policy.m`
- `be2_periodic/tests/test_BE2_velocity_convergence_with_fft_startup.m`
- `be2_periodic/tests/test_BE2_compare_startup_policies_convergence.m`
- `be2_periodic/tests/test_BE2_startup_parameter_compatibility_audit.m`
- `be2_periodic/tests/test_BE2_round29_exact_state_residual_scaling_unchanged.m`
- `be2_periodic/tests/test_BE2_round29_no_production_runner.m`
- `be2_periodic/reports/codex_report_round_29.md`

## Startup Policy Integration

Added experiment-layer policy adapter:

```matlab
[state_start, startup_info] = BE2_apply_startup_policy(state0, ops, params, opts)
```

Supported policies:

```text
fft_first_order_startup
legacy_smoke_startup
first_order_startup
constant_history
```

`BE2_temporal_convergence_smoke_experiment_v2` now defaults to:

```text
opts.startup_policy = "fft_first_order_startup"
```

For FFT startup, the adapter calls:

```matlab
BE2_step1_startup_periodic(state0, ops, params, opts)
```

and records:

```text
source = fft_first_order_startup
used_first_order_projection = true
used_analytic_jvp = true
startup_dt_consumed = dt
```

`constant_history` remains a no-startup diagnostic baseline and consumes no
time step.

## FFT Startup In Convergence Experiments

Default v2 smoke settings remained small:

```text
Nx = Ny = 4
T = 2e-5
dt_list = [1e-5, 5e-6, 2.5e-6]
dt_ref = 1.25e-6
```

With FFT startup:

```text
q_l2_errors          = [6.2843513e-08, 2.6933641e-08, 8.9779996e-09]
v_l2_errors          = [2.0899142e-08, 8.9566171e-09, 2.9846935e-09]
combined_qv_l2       = [6.6227496e-08, 2.8383833e-08, 9.4611243e-09]
q_l2_orders          = [1.2223546, 1.5849433]
v_l2_orders          = [1.2224179, 1.5853711]
combined_qv_orders   = [1.2223609, 1.5849859]
```

The result is informative as a smoke diagnostic, but it is not a production
second-order validation.

## Startup Parameter Compatibility Audit

Added:

```matlab
audit = BE2_startup_parameter_compatibility_audit(params, opts)
```

The FFT first-order C++ kernel is normalized and does not include explicit
`c`, `zeta`, `I22`, or `m0` factors.  The audit warns when these are not:

```text
c = 1, zeta = 1, I22 = 1, m0 = 1
```

The convergence smoke parameters use:

```text
c = 0.7, zeta = 0.8, I22 = 0.9, m0 = 1.2
```

so reports record:

```text
startup_parameter_warning_present = true
```

The warning does not stop smoke runs and does not change any second-order
formula.

## Velocity Convergence With FFT Startup

`BE2_velocity_convergence_with_fft_startup` reports:

```text
startup_policy = fft_first_order_startup
v_orders       = [1.2224179, 1.5853711]
vtilde_orders  = [1.2218898, 1.5849779]
vprojected_orders = [1.2224179, 1.5853711]
q_orders       = [1.2223546, 1.5849433]
combined_qv_orders = [1.2223609, 1.5849859]
velocity_order_conclusion = velocity_below_second_order_unresolved
```

Diagnostics:

```text
max_div_after_projection = 1.220613690209593e-09
q_margin_min = 0.3104464675192967
reference_quality = stronger_smoke_reference
```

FFT startup does not make the current self-reference velocity diagnostic
second order.

## Startup Policy Comparison

`BE2_compare_startup_policies_convergence` compared:

```text
legacy_smoke_startup
first_order_startup
fft_first_order_startup
```

Last finite observed orders:

```text
v_last_orders = [1.5862252, 1.5862252, 1.5853711]
q_last_orders = [1.9198175, 1.9198175, 1.5849433]
```

Conclusion:

```text
startup_policy_not_dominant
```

`BE2_compare_startup_policies_velocity` also compared:

```text
constant_history
first_order_startup
fft_first_order_startup
```

with:

```text
v_order_difference = 8.540355310546754e-04
startup_policy_conclusion = startup_policy_not_dominant
```

Interpretation: the existing velocity observed order issue is not explained by
the startup policy in this smoke setup.

## Round 27 Scaling Unchanged

`test_BE2_round29_exact_state_residual_scaling_unchanged` re-ran the Round 27
exact-state truncation residual scaling audit:

```text
RQ_orders = [2.9999125, 2.9999580, 2.9999173]
Rv_orders = [2.9997660, 2.9998756, 2.9999416]
R_orders  = [2.9997678, 2.9998766, 2.9999413]
R_over_dt_orders = [1.9997678, 1.9998766, 1.9999413]
projection_count = [0, 0, 0, 0]
min_q_distance_to_lower = 0.3326763008043946
```

Conclusion remains:

```text
residual_scaling_consistent_with_third_order_local_residual_smoke
```

The startup policy layer does not affect the exact-state residual audit.

## Q Margin And Divergence

FFT startup convergence diagnostics:

```text
min_q_margin = 0.3104464675192967
max_div_after_projection = 4.882454760838374e-09
```

Velocity diagnostics:

```text
max_div_after_projection = 1.220613690209593e-09
```

All are inside smoke thresholds.

## No-Production / No-FD / No-Legacy Audit

Round 29 no-production audit:

```text
production_stepper_file_count = 0
production_solver_file_count = 0
trajectory_runner_file_count = 0
forbidden_matvec_hit_count = 0
dirichlet_second_order_file_count = 0
legendre_derivative_hit_count = 0
residual_mutation_inf = 0
jvp_mutation_inf = 0
legacy_recent_file_count = 0
```

Independent command-line audits also found:

- no forbidden production runner/stepper/production Newton-GMRES files
- no forbidden source matvec text in startup/experiments/diagnostics/JVP/residual/solver paths
- no `BE_legendre_derivatives` or `BE_legendre_operators` calls in `src`
- no changed `matlab/` legacy files
- fixture hashes unchanged

## Forbidden Files

No forbidden files were modified:

- no Round 04/05/06 residual formula changes
- no Round 10/11 analytic JVP formula changes
- no fixture changes
- no production trajectory runner
- no production stepper
- no Dirichlet/LGL second-order path
- no legacy `../matlab` edits

## Test Results

Command run:

```matlab
startup_be2
run_all_tests_be2
```

Result:

```text
Running 159 BE2 tests...
All BE2 tests passed.
```

New Round 29 tests passed:

- `test_BE2_apply_startup_policy`
- `test_BE2_velocity_convergence_with_fft_startup`
- `test_BE2_compare_startup_policies_convergence`
- `test_BE2_startup_parameter_compatibility_audit`
- `test_BE2_round29_exact_state_residual_scaling_unchanged`
- `test_BE2_round29_no_production_runner`

## Uncertainties

- FFT startup is normalized; current convergence smoke parameters trigger a
  compatibility warning for `c/zeta/I22/m0`.
- The existing smoke reference remains sensitive to reference refinement.
- FFT startup does not resolve the low velocity observed order in the current
  self-reference setup.

## Next Recommendations

1. Move from self-reference smoke convergence to a forced full BE2
   manufactured solve using the Round 27 full continuous forcing map.
2. If startup parameter matching matters, implement a parameterized first-order
   startup kernel in a separate round rather than altering second-order
   residual/JVP formulas.
3. Keep pressure diagnostics separate from q/v convergence conclusions.
