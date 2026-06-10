# Codex Report Round 31

## Scope

Round 31 adds reference-free ntime-doubling / Cauchy self-convergence tools and
a spatial contamination diagnostic.  It does not modify second-order residual
or JVP formulas and does not add a production runner, production stepper, or
production Newton-GMRES solver.

## Modified Files

None.  Round 31 only added documentation, experiment helpers, tests, a manual
example script, and this report.

## New Files

- `be2_periodic/docs/NTIME_DOUBLING_SELF_CONVERGENCE_SPEC.md`
- `be2_periodic/docs/SPATIAL_ERROR_CONTAMINATION_CHECK.md`
- `be2_periodic/docs/CONVERGENCE_N31_PROTOCOL.md`
- `be2_periodic/docs/SELF_CONVERGENCE_INTERPRETATION_NOTES.md`
- `be2_periodic/src/experiments/BE2_run_ntime_doubling_case.m`
- `be2_periodic/src/experiments/BE2_compute_adjacent_ntime_differences.m`
- `be2_periodic/src/experiments/BE2_estimate_orders_from_adjacent_differences.m`
- `be2_periodic/src/experiments/BE2_ntime_doubling_self_convergence_experiment.m`
- `be2_periodic/src/experiments/BE2_spatial_contamination_check.m`
- `be2_periodic/src/experiments/BE2_ntime_doubling_report_summary.m`
- `be2_periodic/examples/run_BE2_ntime_doubling_n31.m`
- `be2_periodic/tests/test_BE2_compute_adjacent_ntime_differences.m`
- `be2_periodic/tests/test_BE2_estimate_orders_from_adjacent_differences.m`
- `be2_periodic/tests/test_BE2_ntime_doubling_self_convergence_smoke.m`
- `be2_periodic/tests/test_BE2_spatial_contamination_check_smoke.m`
- `be2_periodic/tests/test_BE2_round31_no_production_runner.m`
- `be2_periodic/reports/codex_report_round_31.md`

## Ntime-Doubling Method

For each `ntime = N`, the code independently runs the same initial state to the
same final time:

```text
dt = T / N
startup_policy = fft_first_order_startup
```

Adjacent Cauchy differences are:

```text
E_N(q)      = ||q_{2N}(T) - q_N(T)||
E_N(v)      = ||v_{2N}(T) - v_N(T)||
E_N(vtilde) = ||vtilde_{2N}(T) - vtilde_N(T)||
E_N(qv)     = sqrt(E_N(q)^2 + E_N(v)^2)
```

Orders are:

```text
order_N = log2(E_N / E_{2N})
```

Pressure is diagnostic-only:

```text
p_zero_mean_l2
gradp_l2
```

Pressure is not included in `combined_qv_l2`.

## Smoke Self-Convergence Result

Default test-scale smoke settings:

```text
Nx = Ny = 4
T = 4e-5
ntime_list = [2, 4, 8, 16]
dt_list = [2e-5, 1e-5, 5e-6, 2.5e-6]
startup_policy = fft_first_order_startup
reference_free = true
```

Adjacent differences:

```text
q_l2           = [7.1798107e-08, 3.5901804e-08, 1.7951604e-08]
v_l2           = [2.3939352e-08, 1.1954496e-08, 5.9690048e-09]
vtilde_l2      = [3.7857012e-07, 1.8939455e-07, 9.4693939e-08]
combined_qv_l2 = [7.5683953e-08, 3.7839787e-08, 1.8917958e-08]
```

Observed orders:

```text
q_l2           = [0.99988947, 0.99994356]
v_l2           = [1.0018308, 1.001991]
vtilde_l2      = [0.9991657, 1.0000509]
combined_qv_l2 = [1.0000835, 1.0001476]
```

Diagnostics:

```text
q_margin_min = 0.3104542565312994
max_div_after_projection = 9.763648654447102e-09
solver_success = [true, true, true, true]
conclusion = velocity_below_second_order_in_self_convergence
```

This smoke result is intentionally not massaged into a second-order claim.  It
shows that the reference-free framework can expose a below-second-order trend
in the unforced smoke setting.

## N=31 Status

The full requested n=31 manual run:

```text
Nx = Ny = 31
T = 2e-3
ntime_list = [2,4,8,16,32,64,128,256,512]
```

was not completed in this turn.  Reason:

```text
n=31 with the full ntime list is a long manual experiment; even a partial
n=31 run exceeded the normal short command window before returning.
```

A runnable manual example was added:

```text
be2_periodic/examples/run_BE2_ntime_doubling_n31.m
```

The file is explicitly marked:

```text
This is a manual experiment script, not a production trajectory runner.
```

### Partial N=31 Smoke

A partial n=31 run was completed after the full tests:

```text
Nx = Ny = 31
T = 4e-5
ntime_list = [2, 4, 8]
dt_list = [2e-5, 1e-5, 5e-6]
startup_policy = fft_first_order_startup
```

Adjacent differences:

```text
q_l2           = [7.1878e-08, 3.5942e-08]
v_l2           = [1.7530e-08, 8.7682e-09]
vtilde_l2      = [3.7848e-07, 1.8926e-07]
combined_qv_l2 = [7.3985e-08, 3.6996e-08]
p_zero_mean_l2 = [3.5106e+03, 7.0212e+03]
gradp_l2       = [2.4865e+03, 4.9731e+03]
```

Observed orders:

```text
q_l2           = 0.9999
v_l2           = 0.9995
vtilde_l2      = 0.9999
combined_qv_l2 = 0.9999
p_zero_mean_l2 = NaN
gradp_l2       = NaN
```

Diagnostics:

```text
q_margin_min = 0.3100
max_div_after_projection = 9.7935e-14
solver_success = [true, true, true]
reference_free = true
conclusion = velocity_below_second_order_in_self_convergence
```

This partial n=31 result is not the requested full long run.  It suggests that
for this short unforced self-convergence setup the adjacent differences are
still approximately first order even on n=31, but it is not enough to conclude
the full n=31 protocol outcome.

## Pressure Diagnostics

Pressure and pressure-gradient differences are computed and reported with
gauge handling:

- `p_zero_mean_l2` subtracts the mean pressure difference.
- `gradp_l2` uses the periodic pressure-gradient diagnostic.
- Neither pressure metric enters `combined_qv_l2`.

In the n=31 partial smoke, pressure differences were nonmonotone:

```text
p_zero_mean_l2 = [3.5106e+03, 7.0212e+03]
gradp_l2       = [2.4865e+03, 4.9731e+03]
```

The corresponding pressure orders were marked `NaN`; no pressure-based q/v
claim was made.

## Spatial Contamination Check

Small-grid spatial smoke settings:

```text
n_list = [4, 6]
ntime = 4
T = 4e-5
```

Diagnostic differences:

```text
q_l2 = 1.515458059832182e-04
v_l2 = 2.390277199988481e-04
vtilde_l2 = 3.55317057446711e-04
p_zero_mean_l2 = 77.14860731720914
gradp_l2 = 54.31195687750977
```

Diagnostics:

```text
q_margin_min = 0.3104542930396278
max_div_after_projection = 4.882454760838374e-09
spatial_contamination_conclusion = need_n63_confirmation
```

The check ran and produced finite diagnostics.  It does not prove or disprove
space-error contamination at n=31; n=63 remains a manual confirmation option.

## Solver Diagnostics

Smoke self-convergence:

```text
solver_success = [true, true, true, true]
q_margin_min = 0.3104542565312994
max_div_after_projection = 9.763648654447102e-09
```

Partial n=31:

```text
solver_success = [true, true, true]
q_margin_min = 0.3100
max_div_after_projection = 9.7935e-14
```

No failed nonlinear solve was hidden; failed runs would mark adjacent
differences invalid.

## No-Production / No-FD / No-Legacy Audit

Round 31 no-production audit:

```text
checked_new_file_count = 6
production_stepper_file_count = 0
production_solver_file_count = 0
trajectory_runner_file_count = 0
forbidden_matvec_hit_count = 0
dirichlet_second_order_file_count = 0
legendre_derivative_hit_count = 0
residual_mutation_inf = 0
jvp_mutation_inf = 0
legacy_recent_file_count = 0
manual_example_marked = true
```

No forbidden files were modified:

- no Round 04/05/06 residual formula changes
- no Round 10/11 analytic JVP formula changes
- no fixture changes
- no production trajectory runner
- no production stepper
- no production Newton-GMRES solver
- no `../matlab` edits
- no Dirichlet/LGL path
- no production finite-difference matvec

## Test Results

Command run:

```matlab
startup_be2
run_all_tests_be2
```

Result:

```text
Running 171 BE2 tests...
All BE2 tests passed.
```

New Round 31 tests passed:

- `test_BE2_compute_adjacent_ntime_differences`
- `test_BE2_estimate_orders_from_adjacent_differences`
- `test_BE2_ntime_doubling_self_convergence_smoke`
- `test_BE2_spatial_contamination_check_smoke`
- `test_BE2_round31_no_production_runner`

## Uncertainties

- The formal n=31 `ntime=[2..512]`, `T=2e-3` run was not completed.
- The partial n=31 short run still shows approximately first-order adjacent
  self-convergence, but it is not a substitute for the full manual protocol.
- The spatial check needs n=63 confirmation before claiming n=31 space error
  is small.
- The unforced smoke self-convergence behavior differs from the Round 30 full
  continuous-forced manufactured solve, which showed promising q/v second-order
  behavior.

## Next Recommendations

1. Run `examples/run_BE2_ntime_doubling_n31.m` as a manual long experiment and
   save the report/summary output.
2. Add a manual n=31/n=63 spatial contamination run if the full n=31
   self-convergence still looks first order.
3. If n=31 self-convergence remains first order with solver success and small
   spatial contamination, audit whether the unforced smoke initial data or
   time window is dominated by first-order startup/Cauchy transients.
4. Keep using Round 30 manufactured continuous-forced solve as the controlled
   q/v time-discretization check, and keep pressure separate from q/v primary
   metrics.
