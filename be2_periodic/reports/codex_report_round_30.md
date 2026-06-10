# Codex Report Round 30

## Scope

Round 30 implements an experiment-only full BE2 continuous-forced
manufactured solve using the Round 27 full continuous forcing map.  It directly
compares numerical `q/v/vtilde` against manufactured exact fields and keeps
pressure diagnostics separate from primary q/v accuracy.

No production residual/JVP formula was modified.  No production runner,
production stepper, production Newton-GMRES solver, large-grid run, long run,
Dirichlet/LGL path, or legacy MATLAB edit was added.

## Modified Files

None.  Round 30 only added experiment, test, doc, and report files.

## New Files

- `be2_periodic/docs/FULL_BE2_CONTINUOUS_FORCED_SOLVE_SPEC.md`
- `be2_periodic/docs/FULL_BE2_MANUFACTURED_ACCURACY_PROTOCOL.md`
- `be2_periodic/docs/EXACT_HISTORY_STARTUP_FOR_FORCED_BE2.md`
- `be2_periodic/docs/FORCED_FULL_BE2_SOLVER_LIMITATIONS.md`
- `be2_periodic/src/experiments/BE2_make_full_forced_exact_history.m`
- `be2_periodic/src/experiments/BE2_make_full_continuous_forced_jvp_operator.m`
- `be2_periodic/src/experiments/BE2_newton_smoke_solve_full_continuous_forced.m`
- `be2_periodic/src/experiments/BE2_step2_full_continuous_forced_manufactured_smoke.m`
- `be2_periodic/src/experiments/BE2_run_short_full_continuous_forced_manufactured.m`
- `be2_periodic/src/experiments/BE2_full_continuous_forced_accuracy_experiment.m`
- `be2_periodic/src/experiments/BE2_full_continuous_forced_error_norms.m`
- `be2_periodic/src/experiments/BE2_full_continuous_forced_report_summary.m`
- `be2_periodic/tests/test_BE2_make_full_forced_exact_history.m`
- `be2_periodic/tests/test_BE2_full_continuous_forced_jvp_operator.m`
- `be2_periodic/tests/test_BE2_newton_smoke_solve_full_continuous_forced.m`
- `be2_periodic/tests/test_BE2_step2_full_continuous_forced_manufactured_smoke.m`
- `be2_periodic/tests/test_BE2_run_short_full_continuous_forced_manufactured.m`
- `be2_periodic/tests/test_BE2_full_continuous_forced_accuracy_experiment.m`
- `be2_periodic/tests/test_BE2_round30_no_production_runner.m`
- `be2_periodic/reports/codex_report_round_30.md`

## Exact-History Startup

Round 30 uses exact manufactured history to isolate the full BE2 time
discretization:

```text
q_prev = q_exact(t0 - dt)
q_cur  = q_exact(t0)
v_prev = v_exact(t0 - dt)
v_cur  = v_exact(t0)
p_cur  = p_exact(t0)
```

This is intentionally separate from the Round 28/29 FFT startup.  FFT startup
remains the convergence-smoke startup candidate, while exact history is used
here only to remove startup error from the manufactured solve.

Exact-history diagnostics:

```text
startup_mode = exact_history
q_cur_distance_to_lower = 0.3326666666666667
qbar_projection_count = 0
div_v_cur_l2 = 4.286263797015736e-18
pressure_mean_cur = 0
```

## Full Continuous-Forced Residual/JVP Operator

The full forced residual is:

```text
R_Q_forced = R_Q_unforced - dt * f_Q(t_n + dt/2)
R_v_forced = R_v_unforced - dt * f_v(t_n + dt/2)
```

The forcing is independent of the unknown vector, so:

```text
J_forced = J_unforced
```

`BE2_make_full_continuous_forced_jvp_operator` stores `R_base` from the full
continuous-forced residual and applies the existing analytic coupled JVP:

```matlab
BE2_jvp_residual_coupled_second_order_periodic(...)
```

Operator diagnostics:

```text
R_base_inf = 0
J_direct_relative_error = 0
J_audit_relative_error = 9.962414735980982e-11
R_base_norm = 1.053382053110246e-07
used_analytic_jvp = true
```

The audit check in the test uses residual sampling only as a test diagnostic,
not as a production or experiment matvec path.

## One-Step Forced Manufactured Diagnostics

One full continuous-forced manufactured step at `dt = 1e-3`:

```text
initial_residual_norm = 1.053389521329037e-07
final_residual_norm = 2.563656166914112e-17
residual_reduction_ratio = 2.433720969313999e-10
q_l2 = 3.870081314438834e-12
v_l2 = 2.310231384241245e-11
vtilde_l2 = 4.238797552949758e-11
p_zero_mean_l2 = 9.57577705973097e-08
gradp_l2 = 9.575777059730947e-08
div_after_projection = 7.512136525397333e-17
q_distance_to_lower = 0.3326666676261085
qbar_projection_count = 0
used_analytic_jvp = true
forcing_norm = 0.5031357735461514
```

Pressure remains auxiliary; it is not part of the primary q/v combined norm.

## Short-Run Diagnostics

Short run:

```text
dt = 1e-3
T = 2e-3
num_steps = 2
```

Result:

```text
final_t = 0.002
q_l2 = 7.710795292611588e-12
v_l2 = 4.61520813821952e-11
vtilde_l2 = 5.815430058936859e-11
max_div_after_projection = 2.16954356436852e-14
min_q_distance_to_lower = 0.3326666676261085
max_qbar_projection_count = 0
max_residual_reduction_ratio = 2.951893201996589e-10
```

The short run stores lightweight per-step diagnostics only and does not save
closure blocks.

## Accuracy Experiment

Default Round 30 smoke settings:

```text
Nx = Ny = 4
T = 2e-3
dt_list = [1e-3, 5e-4, 2.5e-4]
manufactured_q_amplitude = 1e-3
startup_mode = exact_history
model = full_be2_continuous_forced
```

Errors:

```text
q_errors = [7.7107953e-12, 1.9453648e-12, 5.1621712e-13]
v_errors = [4.6152081e-11, 1.1537933e-11, 2.8845088e-12]
vtilde_errors = [5.8154301e-11, 1.2354714e-11, 2.9368258e-12]
p_zero_mean_errors = [4.2291166e-10, 1.0623664e-10, 3.6697019e-11]
gradp_errors = [4.2290636e-10, 1.0606163e-10, 3.2844739e-11]
combined_qv_errors = [4.6791783e-11, 1.1700784e-11, 2.9303363e-12]
```

Observed orders:

```text
q_orders = [1.986839, 1.9139908]
v_orders = [2.0000109, 1.9999873]
vtilde_orders = [2.2348242, 2.0727321]
combined_qv_orders = [1.99965, 1.9974671]
```

Interpretation:

```text
is_informative = true
notes = full BE2 continuous-forced manufactured smoke shows promising q/v order;
        this is not a production-grade validation
```

This directly supports the conclusion that, in the controlled full
continuous-forced manufactured smoke setup, the q/v time-error trend is close
to second order.  It does not complete production-grade full BE2 validation.

## Solver Diagnostics

The full forced Newton smoke solve uses the analytic JVP and residual-decrease
line search.  Representative solve diagnostics:

```text
initial_residual_norm = 1.053562487363342e-07
final_residual_norm = 4.412888144042678e-17
residual_reduction_ratio = 4.188539547460943e-10
iterations = 1
reason = residual_tolerance
used_analytic_jvp = true
q_distance_to_lower = 0.3326666676261085
```

All accuracy-experiment solver-success flags were true:

```text
solver_success = [true, true, true]
```

## Q Margin And Divergence

Accuracy experiment diagnostics:

```text
max_div_after_projection = 2.16954356436852e-14
min_q_distance_to_lower = 0.3326666667268139
max_qbar_projection_count = 0
max_forcing_projection_count = 0
```

The manufactured fields stayed in the smooth interior admissible regime, so
qbar projection did not contaminate the order check.

## No-Production / No-FD / No-Legacy Audit

Round 30 no-production audit:

```text
checked_new_file_count = 8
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

No forbidden files were modified:

- no Round 04/05/06 production residual formula changes
- no Round 10/11 production analytic JVP formula changes
- no fixture changes
- no production trajectory runner
- no production stepper
- no production Newton-GMRES solver
- no legacy `../matlab` edits
- no Dirichlet/LGL second-order path

## Test Results

Command run:

```matlab
startup_be2
run_all_tests_be2
```

Result:

```text
Running 166 BE2 tests...
All BE2 tests passed.
```

New Round 30 tests passed:

- `test_BE2_make_full_forced_exact_history`
- `test_BE2_full_continuous_forced_jvp_operator`
- `test_BE2_newton_smoke_solve_full_continuous_forced`
- `test_BE2_step2_full_continuous_forced_manufactured_smoke`
- `test_BE2_run_short_full_continuous_forced_manufactured`
- `test_BE2_full_continuous_forced_accuracy_experiment`
- `test_BE2_round30_no_production_runner`

## Uncertainties

- The experiment is still smoke-scale: `Nx=Ny=4`, short `T`, and small
  manufactured amplitude.
- The Newton initial guess uses exact manufactured fields plus a small
  deterministic perturbation to avoid an uninformative exact-state early exit.
- This result does not explain the self-reference smoke convergence order by
  itself; it shows that the controlled full forced manufactured solve has a
  promising q/v second-order trend.
- Pressure diagnostics are finite but not used as primary convergence criteria.

## Next Recommendations

1. Repeat the full continuous-forced manufactured solve with one or two
   slightly varied manufactured amplitudes and time windows, still on small
   grids.
2. Compare exact-history startup against FFT step-1 startup inside the same
   full forced manufactured setup.
3. If the smoke trend remains stable, add a documented reference-quality tier
   for a broader but still bounded manufactured verification run.
4. Keep pressure errors separate from primary q/v convergence conclusions.
