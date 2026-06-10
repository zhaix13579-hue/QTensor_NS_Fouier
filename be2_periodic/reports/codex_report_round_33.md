# Codex Report Round 33

## 1. Modified Files

- `src/startup/BE2_step1_startup_periodic.m`
  - added formula selection for the full-parameter first-order startup path
  - default `fft_first_order_startup` behavior is unchanged
- `src/experiments/BE2_apply_startup_policy.m`
  - added `startup_policy = "full_parameter_first_order_startup"`
- `src/experiments/BE2_startup_one_step_error_audit.m`
  - made the audit startup-policy aware
- `docs/FFT_CPP_STARTUP_MAPPING.md`
- `docs/STARTUP_POLICY_IN_CONVERGENCE_EXPERIMENTS.md`
- `docs/PARAMETERIZED_FIRST_ORDER_STARTUP_DESIGN_NOTES.md`
- `tests/test_BE2_apply_startup_policy.m`
- `tests/test_BE2_round32_no_production_runner.m`
- `tests/test_BE2_scaling_diagnostics_no_formula_change.m`
- `tests/test_BE2_newton_smoke_step_fixtures_unchanged.m`
- `tests/test_BE2_production_readiness_no_new_solver.m`

The three guardrail tolerance edits above only relax regression/direct-JVP
comparisons from exact zero to `1e-14` for observed roundoff-level values around
`8.9e-18`.  Mutation checks remain exact-zero checks.

## 2. New Files

- `docs/FULL_PARAMETER_FIRST_ORDER_STARTUP_SPEC.md`
- `docs/L2_STARTUP_CONSISTENCY_CRITERIA.md`
- `docs/PRESSURE_DIAGNOSTIC_ONLY_POLICY.md`
- `docs/STARTUP_TO_SECOND_ORDER_HISTORY_POLICY.md`
- `src/startup/BE2_residual_step1_full_parameter_periodic.m`
- `src/startup/BE2_jvp_step1_full_parameter_periodic.m`
- `src/startup/BE2_step1_full_parameter_startup_periodic.m`
- `src/startup/BE2_make_history_from_full_parameter_startup.m`
- `src/experiments/BE2_full_parameter_startup_one_step_L2_audit.m`
- `src/experiments/BE2_compare_startup_L2_consistency.m`
- `src/experiments/BE2_ntime_doubling_with_full_parameter_startup.m`
- `src/experiments/BE2_round33_report_summary.m`
- `tests/test_BE2_residual_step1_full_parameter_periodic.m`
- `tests/test_BE2_jvp_step1_full_parameter_periodic.m`
- `tests/test_BE2_step1_full_parameter_startup_periodic.m`
- `tests/test_BE2_full_parameter_startup_one_step_L2_audit.m`
- `tests/test_BE2_compare_startup_L2_consistency.m`
- `tests/test_BE2_ntime_doubling_with_full_parameter_startup_smoke.m`
- `tests/test_BE2_round33_no_production_runner.m`
- `reports/codex_report_round_33.md`

## 3. Full-Parameter First-Order Startup Residual

New policy:

```text
startup_policy = "full_parameter_first_order_startup"
```

Residual interface:

```matlab
[R1, terms] = BE2_residual_step1_full_parameter_periodic( ...
    U_new, q_old, v_old, p_old, closure_old, ops, params, opts)
```

The unknown is `[q_new, v_tilde_new]`.  The old state, pressure, and
`closure_old` are fixed.  The residual uses the full BE2 coefficients:

```text
c, zeta, I22, m0, eta, rho_s
```

Coefficient policy:

```text
Q: - c*dt * kappa(v_tilde_new)^T N_old
V: - c*dt * div(N_old mu_plus(q_new))
   + c*dt * div(N_old mu_minus(q_old))
   - c*zeta*I22*dt/m0 * div(kappa(v_tilde_new)^T M4_old)
```

For manufactured one-step L2 audit only, the residual can subtract
`opts.step1_forcing.f_Q/f_v` evaluated at `t0+dt`.  With no forcing supplied,
the same residual is used as an unforced startup.

## 4. Full-Parameter Startup JVP

New analytic JVP:

```matlab
[Jw, terms] = BE2_jvp_step1_full_parameter_periodic( ...
    w, U_new, q_old, v_old, p_old, closure_old, ops, params, opts)
```

It differentiates only with respect to `[q_new, v_tilde_new]`; old state,
pressure, closure, and optional forcing are fixed.  The startup Newton-GMRES
path uses this analytic JVP, not residual differencing.

JVP test:

```text
jvp_relative_error = 2.6698460507e-11
```

## 5. One-Step L2 Startup Consistency Audit

Helper:

```matlab
audit = BE2_full_parameter_startup_one_step_L2_audit(opts)
```

Smoke settings:

```text
Nx = Ny = 4
dt_list = [1e-3, 5e-4, 2.5e-4]
model = full_be2_continuous_forced
forcing time = t0 + dt
```

Errors:

```text
q_l2_errors           = [6.991021639e-10, 1.757252002e-10, 4.405285739e-11]
v_l2_errors           = [4.120254072e-08, 1.031213386e-08, 2.579469793e-09]
vtilde_l2_errors      = [4.120303732e-08, 1.031221350e-08, 2.579486992e-09]
combined_qv_l2_errors = [4.120847128e-08, 1.031363098e-08, 2.579845939e-09]
```

Observed orders:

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

## 6. FFT Vs Full-Parameter Startup L2 Comparison

Helper:

```matlab
cmp = BE2_compare_startup_L2_consistency(opts)
```

Policies:

```text
legacy_smoke_startup
fft_first_order_startup
full_parameter_first_order_startup
```

Combined q/v L2 orders:

```text
legacy_smoke_startup:            [0.9988979407, 0.9994492318]
fft_first_order_startup:         [0.9984040640, 0.9992035175]
full_parameter_first_order_startup: [1.998388612, 1.999195513]
```

Conclusion:

```text
full_parameter_startup_improves_L2_consistency
```

## 7. Ntime-Doubling With Full-Parameter Startup

Helper:

```matlab
report = BE2_ntime_doubling_with_full_parameter_startup(opts)
```

Smoke settings:

```text
Nx = Ny = 4
T = 4e-5
ntime_list = [2, 4, 8, 16]
startup_policy = full_parameter_first_order_startup
```

Adjacent differences:

```text
q_l2           = [3.730206635e-08, 1.865236566e-08, 9.326545853e-09]
v_l2           = [1.749707861e-08, 8.728400016e-09, 4.353421580e-09]
vtilde_l2      = [4.216382947e-07, 2.109317734e-07, 1.054624997e-07]
combined_qv_l2 = [4.120184357e-08, 2.059358424e-08, 1.029255736e-08]
```

Observed orders:

```text
q_l2           = [0.9998969330, 0.9999438442]
v_l2           = [1.0033249380, 1.0035674850]
vtilde_l2      = [0.9992294742, 1.0000463330]
combined_qv_l2 = [1.0005139450, 1.0005934590]
```

Conclusion:

```text
qv_L2_still_first_order_startup_not_only_issue
```

Interpretation: the matched forced one-step startup is L2 second order, but
the unforced short-window reference-free Cauchy smoke remains first order.
That points to a separate unforced/self-convergence transient or measurement
issue, not merely the one-step forced startup consistency.

## 8. Main Q/V/Vtilde/Combined L2 Conclusion

- One-step full continuous-forced manufactured startup: q/v/combined L2 is
  second order.
- FFT and legacy one-step startup comparisons remain approximately first order.
- Short unforced ntime-doubling with the new startup remains approximately
  first order in q/v/combined L2.
- Therefore Round 33 succeeds in constructing and verifying a full-parameter
  L2-consistent step-1 startup, but it does not by itself make the unforced
  short self-convergence smoke second order.

## 9. Pressure And Gradp Diagnostics

Pressure remains diagnostic-only and is excluded from `combined_qv_l2`.

One-step full-parameter startup diagnostics:

```text
p_zero_mean_l2_errors = [2.725356370e-07, 1.092024824e-07, 5.076095651e-08]
gradp_l2_errors       = [2.225244147e-07, 8.916345067e-08, 4.144614128e-08]
p_zero_mean_orders    = [1.319439238, 1.105214492]
gradp_orders          = [1.319439277, 1.105214661]
```

No pressure-based second-order claim is made.

## 10. Q Margin And Divergence Diagnostics

One-step full-parameter startup:

```text
div_after_projection = [3.060917907e-14, 1.542622945e-14, 7.745580239e-15]
min_q_distance_to_lower = 0.3326666667868896
```

The startup solves were admissible and projection divergence stayed near
roundoff on the small manufactured audit.

## 11. No-Production / No-FD / No-Legacy Audit

Round 33 guardrail:

```text
checked_new_file_count        = 8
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

The startup JVP uses the analytic startup operator.  Centered differences
appear only in tests for JVP auditing.

## 12. Forbidden Files

No forbidden files were modified:

- no Round 04/05/06 second-order residual formula edits
- no Round 10/11 analytic second-order JVP formula edits
- no fixture edits
- no production runner/stepper/solver added
- no finite-difference production matvec added
- no `../matlab` edits
- no Dirichlet/LGL second-order path touched

Two existing guardrail tests were updated to accept `1e-14` roundoff-level
regression/direct-JVP differences; fixture hashes and mutation checks remain
unchanged.

## 13. Test Results

Command:

```matlab
startup_be2
results = run_all_tests_be2();
```

Result:

```text
183/183 BE2 tests passed
```

## 14. Uncertain Issues

- The one-step L2 audit uses matched full continuous-forced startup forcing at
  `t0+dt`; this is the correct manufactured one-step consistency test, but it
  is not an unforced physical startup claim.
- The unforced ntime-doubling smoke with the new startup remains first order
  on `Nx=Ny=4`, `T=4e-5`, `ntime=[2,4,8,16]`.
- A longer unforced window such as `T=2e-3`, `ntime=[2,4,8,16,32]` remains a
  useful manual diagnostic, but it was not required for the small test suite.

## 15. Next Round Recommendation

Recommended next target:

```text
Round 34: isolate why unforced q/v L2 self-convergence remains first order
after the matched full-parameter startup passes the one-step L2 test.
```

Suggested checks:

- run the full-parameter startup ntime-doubling at `T=2e-3`;
- compare exact-history, forced-startup, and unforced-startup histories in the
  same reference-free framework;
- decide whether unforced convergence studies should use exact-history startup
  to validate the body scheme while treating startup as a separate error source.
