# Codex Report Round 32

## 1. Modified Files

- `src/experiments/BE2_run_ntime_doubling_case.m`
  - experiment-layer parameter regime support only
  - no second-order residual/JVP formula changes

## 2. New Files

- `docs/STARTUP_CONSISTENCY_AUDIT_SPEC.md`
- `docs/FFT_STARTUP_PARAMETER_MISMATCH_ANALYSIS.md`
- `docs/STARTUP_TRANSIENT_EFFECT_ON_SELF_CONVERGENCE.md`
- `docs/PARAMETERIZED_FIRST_ORDER_STARTUP_DESIGN_NOTES.md`
- `src/experiments/BE2_startup_one_step_error_audit.m`
- `src/experiments/BE2_compare_startup_parameter_regimes.m`
- `src/experiments/BE2_exact_history_self_convergence_experiment.m`
- `src/experiments/BE2_ntime_doubling_startup_isolation.m`
- `src/experiments/BE2_startup_consistency_report_summary.m`
- `examples/run_BE2_startup_consistency_n31.m`
- `tests/test_BE2_startup_one_step_error_audit.m`
- `tests/test_BE2_compare_startup_parameter_regimes.m`
- `tests/test_BE2_exact_history_self_convergence_experiment.m`
- `tests/test_BE2_ntime_doubling_startup_isolation.m`
- `tests/test_BE2_round32_no_production_runner.m`
- `reports/codex_report_round_32.md`

## 3. Startup One-Step Error Audit

Helper:

```matlab
audit = BE2_startup_one_step_error_audit(opts)
```

Smoke settings:

- `Nx = Ny = 4`
- `dt_list = [1e-3, 5e-4, 2.5e-4]`
- `startup_parameter_regime = current`

Results:

```text
q_errors       = [1.0080e-05, 5.0737e-06, 2.5453e-06]
v_errors       = [6.7315e-05, 3.3691e-05, 1.6854e-05]
vtilde_errors  = [6.7318e-05, 3.3692e-05, 1.6854e-05]
p_errors       = [8.1220e-04, 8.1783e-04, 8.2089e-04]
gradp_errors   = [8.1220e-04, 8.1783e-04, 8.2089e-04]

q_orders       = [0.9904, 0.9952]
v_orders       = [0.9986, 0.9993]
```

Diagnostics:

```text
parameter_warning_present = true
max_div_after_projection  = 6.7504e-14
min_q_distance_to_lower   = 0.3326683
conclusion                = startup_parameter_mismatch_suspected
```

Interpretation: FFT startup one-step q/v/vtilde errors scale approximately
first order in this manufactured comparison.  Because the current parameters
are not normalized-reference compatible, this comparison is diagnostic rather
than a direct accuracy proof for the startup equation.

## 4. Normalized Vs Current Parameter Regime

Helper:

```matlab
cmp = BE2_compare_startup_parameter_regimes(opts)
```

Compared regimes:

```text
normalized: c = 1,   zeta = 1,   I22 = 1,   m0 = 1
current:    c = 0.7, zeta = 0.8, I22 = 0.9, m0 = 1.2
```

Warnings:

```text
normalized warning = false
current warning    = true
```

Startup one-step orders:

```text
startup_q_orders =
  normalized: [0.9904, 0.9952]
  current:    [0.9904, 0.9952]

startup_v_orders =
  normalized: [0.9986, 0.9993]
  current:    [0.9986, 0.9993]
```

Unforced ntime-doubling orders:

```text
self_q_orders =
  normalized: [0.9999, 0.9999]
  current:    [0.9999, 0.9999]

self_v_orders =
  normalized: [1.0031, 1.0042]
  current:    [1.0018, 1.0020]

self_vtilde_orders =
  normalized: [0.9993, 1.0000]
  current:    [0.9992, 1.0001]

self_combined_qv_orders =
  normalized: [1.0002, 1.0003]
  current:    [1.0001, 1.0001]
```

Conclusion:

```text
both_regimes_first_order
```

Interpretation: the parameter warning is real for the current smoke parameters,
but the normalized regime still shows first-order startup and unforced
self-convergence trends.  The mismatch alone does not explain the first-order
trend.

## 5. Exact-History Ntime-Doubling

Helper:

```matlab
report = BE2_exact_history_self_convergence_experiment(opts)
```

Setup:

- full continuous-forced manufactured BE2 solve
- exact manufactured history
- `Nx = Ny = 4`
- `T = 2e-3`
- `ntime_list = [2, 4, 8, 16]`

Adjacent differences:

```text
q_l2           = [5.7706e-12, 1.4471e-12, 3.5309e-13]
v_l2           = [3.4614e-11, 8.6534e-12, 2.1634e-12]
vtilde_l2      = [1.1861e-08, 2.9613e-09, 7.3985e-10]
combined_qv_l2 = [3.5092e-11, 8.7736e-12, 2.1920e-12]
```

Observed orders:

```text
q_orders           = [1.9955, 2.0351]
v_orders           = [2.0000, 2.0000]
vtilde_orders      = [2.0019, 2.0009]
combined_qv_orders = [1.9999, 2.0009]
```

Diagnostics:

```text
max_div_after_projection = 2.1695e-14
min_q_distance_to_lower  = 0.3326667
qbar_projection_count    = 0
conclusion               = ntime_doubling_framework_recovers_second_order_with_exact_history
```

Interpretation: the ntime-doubling adjacent-difference framework can recover
second order when startup is exact and the reference problem is controlled.

## 6. Startup Isolation

Helper:

```matlab
iso = BE2_ntime_doubling_startup_isolation(opts)
```

Policies compared:

```text
exact_history
fft_first_order_startup
legacy_smoke_startup
```

Combined q/v orders:

```text
exact_history:           [1.9999, 2.0009]
fft_first_order_startup: [1.0052, 0.9998]
legacy_smoke_startup:    [0.9992, 1.0058]
```

Startup one-step orders used in the isolation:

```text
q_l2           = [0.9904, 0.9952]
v_l2           = [0.9986, 0.9993]
vtilde_l2      = [0.9986, 0.9993]
combined_qv_l2 = [0.9984, 0.9992]
```

Conclusion:

```text
exact_history_recovers_second_order_but_fft_startup_first_order
```

Interpretation: Round 31's first-order unforced self-convergence is consistent
with a startup/transient dominated short-run measurement.  It is not caused by
the ntime-doubling framework itself.

## 7. Main Q/V/Vtilde/Combined Conclusion

- Full BE2 continuous-forced manufactured solve with exact history remains
  near second order.
- Round 31 unforced short self-convergence remains near first order.
- FFT startup one-step q/v/vtilde error is approximately first order.
- Normalized parameters do not materially improve the unforced self-convergence
  trend.
- Startup/transient dominance is the strongest explanation from this round.
- Parameter mismatch remains a real warning, but it is not sufficient as the
  sole explanation.

## 8. Pressure And Gradp Diagnostics

Pressure is excluded from primary q/v combined norms.

In the startup one-step audit:

```text
p_zero_mean_errors = [8.1220e-04, 8.1783e-04, 8.2089e-04]
gradp_errors       = [8.1220e-04, 8.1783e-04, 8.2089e-04]
```

These diagnostics are not used to decide q/v temporal order.

## 9. No-Production / No-FD / No-Legacy Audit

Round 32 guardrail test:

```text
checked_new_file_count          = 5
production_stepper_file_count   = 0
production_solver_file_count    = 0
trajectory_runner_file_count    = 0
forbidden_matvec_hit_count      = 0
dirichlet_second_order_count    = 0
legendre_derivative_hit_count   = 0
residual_mutation_inf           = 0
jvp_mutation_inf                = 0
legacy_recent_file_count        = 0
parameterized_startup_file_count = 0
```

The optional n=31 script is marked as a manual experiment script and not a
production trajectory runner.

## 10. Forbidden Files

No forbidden files were modified:

- no Round 04/05/06 second-order residual formula edits
- no Round 10/11 analytic JVP formula edits
- no fixture edits
- no production runner/stepper/solver added
- no finite-difference production matvec added
- no `../matlab` edits
- no Dirichlet/LGL second-order path touched

## 11. Test Result

Command run:

```matlab
startup_be2
run_all_tests_be2
```

Result:

```text
176/176 BE2 tests passed
```

## 12. Uncertain Issues

- The startup one-step manufactured comparison uses manufactured fields from
  the controlled forced framework; it is a diagnostic comparison, not a matched
  unforced exact solution for the FFT startup equation.
- The normalized FFT startup still shows first-order behavior, so parameter
  mismatch is not the only explanation.
- The unforced smoke self-reference remains weak for proving temporal order.

## 13. Next Round Recommendation

Recommended next target:

```text
Round 33: parameterized first-order startup consistent with full BE2 parameters
```

The design should derive the first-order startup residual with the same full
BE2 parameter convention as the second-order residual while preserving the
first-order pressure policy `p_new = p_old + phi`.

