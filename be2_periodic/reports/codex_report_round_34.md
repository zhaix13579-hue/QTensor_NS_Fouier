# Codex Report Round 34

## 1. Modified Files

No existing second-order residual/JVP, fixture, production runner, or legacy
MATLAB file was modified.

## 2. New Files

- `docs/L2_SECOND_ORDER_VERIFICATION_PROTOCOL.md`
- `docs/FULL_BE2_L2_MANUFACTURED_VERIFICATION_CASES.md`
- `docs/COMPLETE_SCHEME_WITH_STARTUP_L2_AUDIT.md`
- `docs/PRESSURE_DIAGNOSTIC_ONLY_FOR_L2_VERIFICATION.md`
- `docs/L2_VERIFICATION_ACCEPTANCE_CRITERIA.md`
- `src/experiments/BE2_l2_verification_case_family.m`
- `src/experiments/BE2_run_full_forced_L2_verification_case.m`
- `src/experiments/BE2_complete_scheme_full_parameter_startup_L2_experiment.m`
- `src/experiments/BE2_l2_order_acceptance_check.m`
- `src/experiments/BE2_l2_verification_report_summary.m`
- `examples/run_BE2_L2_verification_n31.m`
- `tests/test_BE2_l2_verification_case_family.m`
- `tests/test_BE2_run_full_forced_L2_verification_case.m`
- `tests/test_BE2_complete_scheme_full_parameter_startup_L2_experiment.m`
- `tests/test_BE2_l2_order_acceptance_check.m`
- `tests/test_BE2_round34_no_production_runner.m`
- `reports/codex_report_round_34.md`

## 3. L2-Only Verification Protocol

Round 34 defines an L2-only full BE2 manufactured verification protocol.

Primary metrics:

```text
q_l2
v_l2
vtilde_l2
combined_qv_l2 = sqrt(q_l2^2 + v_l2^2)
```

Auxiliary pressure diagnostics:

```text
p_zero_mean_l2
gradp_l2
```

Pressure is not included in `combined_qv_l2` and is not used for pass/fail.

The controlled verification uses full BE2 continuous forcing, exact
manufactured data at `t0`, matched startup forcing at `t0 + dt`, midpoint
forcing for second-order steps, and direct final-time comparison against the
exact manufactured state.

## 4. Manufactured Case Family

Helper:

```matlab
cases = BE2_l2_verification_case_family(opts)
```

Cases:

```text
case_01_small_amplitude_q_dominated
case_02_velocity_dominated
case_03_mixed_qv_coupled
```

Case-family smoke diagnostics:

```text
case_count                  = 3
min_q_distance_to_lower     = 0.3320
max_div_v_l2                = 4.2863e-18
max_abs_pressure_mean       = 0
max_qbar_projection_count   = 0
all_forcing_finite          = 1
```

## 5. Exact-History Body-Scheme L2 Check

Round 34 stores exact-history as the body-scheme control, separate from the
complete scheme with startup.  For the primary mixed case:

```text
Nx = Ny = 4
T = 2e-3
ntime_list = [2, 4, 8]
dt_list    = [1e-3, 5e-4, 2.5e-4]
```

Errors:

```text
q_l2           = [6.187609145e-12, 1.554494507e-12, 4.240962369e-13]
v_l2           = [4.117658484e-11, 1.029407002e-11, 2.573554273e-12]
vtilde_l2      = [4.752420442e-11, 1.071187339e-11, 2.600031128e-12]
combined_qv_l2 = [4.163889583e-11, 1.041077955e-11, 2.608263640e-12]
```

Observed orders:

```text
q_l2           = [1.992936550, 1.873981932]
v_l2           = [2.000010678, 1.999979388]
vtilde_l2      = [2.149451662, 2.042610013]
combined_qv_l2 = [1.999853712, 1.996916492]
```

Interpretation: the body-scheme control remains L2 second order for the
primary q/v/combined metrics.

## 6. Full-Parameter Startup One-Step L2 Check

Round 33 already established the matched full-parameter startup one-step L2
consistency:

```text
q_l2_orders           = [1.992182202, 1.996013594]
v_l2_orders           = [1.998390407, 1.999196439]
vtilde_l2_orders      = [1.998396653, 1.999197962]
combined_qv_l2_orders = [1.998388612, 1.999195513]
```

Conclusion:

```text
full_parameter_startup_L2_second_order
```

## 7. Complete Scheme With Startup L2 Check

Main helper:

```matlab
report = BE2_complete_scheme_full_parameter_startup_L2_experiment(opts)
```

Primary settings:

```text
startup_policy = full_parameter_first_order_startup
startup_mode   = matched_full_parameter_startup
Nx = Ny = 4
T = 2e-3
ntime_list = [2, 4, 8]
dt_list    = [1e-3, 5e-4, 2.5e-4]
primary_case = case_03_mixed_qv_coupled
```

Errors:

```text
q_l2           = [6.409553964e-10, 1.601910606e-10, 4.001692391e-11]
v_l2           = [3.665997954e-08, 9.162419954e-09, 2.290282659e-09]
vtilde_l2      = [3.666030544e-08, 9.162488488e-09, 2.290298989e-09]
combined_qv_l2 = [3.666558227e-08, 9.163820196e-09, 2.290632229e-09]
```

Observed orders:

```text
q_l2           = [2.000430323, 2.001111464]
v_l2           = [2.000405386, 2.000203028]
vtilde_l2      = [2.000407420, 2.000203532]
combined_qv_l2 = [2.000405394, 2.000203305]
```

Conclusion:

```text
complete_scheme_startup_L2_second_order_verified
```

## 8. Case-Family Complete-Scheme Orders

The default small-grid case family passed the complete-scheme primary L2
acceptance check for all three cases:

```text
case_01_small_amplitude_q_dominated: combined_qv_l2_orders = [2.000396256, 2.000258560], pass = 1
case_02_velocity_dominated:          combined_qv_l2_orders = [2.000405437, 2.000203269], pass = 1
case_03_mixed_qv_coupled:            combined_qv_l2_orders = [2.000405394, 2.000203305], pass = 1
```

## 9. Higher Spatial Smoke

A higher spatial smoke was run for the mixed case:

```text
Nx = Ny = 8
T = 2e-3
ntime_list = [2, 4, 8]
```

Observed orders:

```text
q_l2           = [2.000336246, 2.000238115]
v_l2           = [2.000405465, 2.000203047]
vtilde_l2      = [2.000407505, 2.000203546]
combined_qv_l2 = [2.000405443, 2.000203058]
```

Diagnostics:

```text
max_div_after_projection = 3.933973899e-13
min_q_distance_to_lower  = 0.3326666701
```

The manual `n=31` example is available at:

```text
examples/run_BE2_L2_verification_n31.m
```

It is explicitly marked as a manual L2 verification experiment and is not part
of the default test suite.

## 10. L2 Acceptance Check

Helper:

```matlab
accept = BE2_l2_order_acceptance_check(report, opts)
```

Default bounds:

```text
primary_order_lower_bound = 1.85
primary_order_upper_bound = 2.15
```

Primary mixed-case acceptance:

```text
primary_L2_pass              = 1
q_L2_pass                    = 1
v_L2_pass                    = 1
combined_qv_L2_pass          = 1
pressure_diagnostic_only     = 1
reason                       = primary_q_v_combined_L2_orders_pass
last_valid_order(q_l2)       = 2.001111464
last_valid_order(v_l2)       = 2.000203028
last_valid_order(combined)   = 2.000203305
```

Artificial acceptance tests also verify:

- artificial second-order report passes;
- artificial first-order report fails;
- pressure order does not affect pass/fail;
- nonmonotone primary errors produce a warning and fail.

## 11. Pressure And Gradp Diagnostics

Complete-scheme primary mixed-case pressure diagnostics:

```text
p_zero_mean_l2 = [1.974125999e-07, 9.433292512e-08, 4.651917613e-08]
gradp_l2       = [1.974125986e-07, 9.433292253e-08, 4.651917116e-08]
p_orders       = [1.065380763, 1.019935858]
gradp_orders   = [1.065380794, 1.019935972]
```

No pressure second-order claim is made.

## 12. Q Margin And Divergence Diagnostics

Complete-scheme primary mixed-case diagnostics:

```text
max_div_after_projection       = 5.670038976e-14
min_q_distance_to_lower        = 0.3326666701
max_qbar_projection_count      = 0
max_forcing_projection_count   = 0
```

The manufactured cases remain admissible and avoid qbar projection.

## 13. Solver Diagnostics

Complete-scheme primary mixed-case solver diagnostics:

```text
solver_success_all             = 1
max_residual_reduction_ratio   = 3.233200860e-10
used analytic JVP              = true through the full continuous-forced smoke path
```

The startup uses the Round 33 analytic full-parameter startup JVP.  No
finite-difference matvec is used in the production or experiment solve path.

## 14. No-Production / No-FD / No-Legacy Audit

Round 34 guardrail:

```text
checked_new_file_count        = 11
production_stepper_file_count = 0
production_solver_file_count  = 0
trajectory_runner_file_count  = 0
forbidden_matvec_hit_count    = 0
dirichlet_second_order_count  = 0
legendre_derivative_hit_count = 0
residual_mutation_inf         = 0
jvp_mutation_inf              = 0
legacy_recent_file_count      = 0
```

## 15. Forbidden Files

No forbidden files were modified:

- no Round 04/05/06 second-order residual formula edits;
- no Round 10/11 analytic second-order JVP formula edits;
- no fixture edits;
- no production runner/stepper/solver added;
- no finite-difference production matvec added;
- no `../matlab` edits;
- no Dirichlet/LGL second-order path touched;
- no pressure term added to `combined_qv_l2`.

## 16. Test Results

Command:

```matlab
startup_be2
results = run_all_tests_be2();
```

Result:

```text
All BE2 tests passed.
TEST_COUNT=188
```

## 17. Uncertain Issues

- The exact-history control is included as a body-scheme check.  Very small
  q errors can be somewhat roundoff-sensitive for some low-amplitude cases,
  so the primary controlled conclusion uses the mixed case and complete
  case-family acceptance.
- Unforced short Cauchy tests remain diagnostic only.  They are not used as
  the primary L2 second-order verification criterion.
- The `n=31` example is provided as a manual smoke path and was not added to
  the default test suite.

## 18. Next Round Recommendation

Suggested Round 35 target:

```text
Turn the Round 34 protocol into a reusable reporting/export workflow for
meeting or paper figures, without changing the numerical formulas.
```

Useful next checks:

- run the manual `n=31` L2 verification case when longer runtime is acceptable;
- add optional CSV/Markdown export for case-family error/order tables;
- decide whether to include only the mixed case or all three cases in the
  eventual paper-facing table.
