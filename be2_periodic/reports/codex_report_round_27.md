# Codex Report Round 27

## Scope

Round 27 implements a full BE2 continuous-forcing exact-state truncation
residual scaling audit.  It does not solve a forced full BE2 trajectory, add a
production runner, or modify production residual/JVP formulas.

## Modified Files

No existing production residual, JVP, fixture, production solver, production
stepper, or legacy MATLAB files were modified.

## New Files

- `be2_periodic/docs/FULL_BE2_CONTINUOUS_FORCING_SPEC.md`
- `be2_periodic/docs/FULL_BE2_TRUNCATION_RESIDUAL_SCALING_SPEC.md`
- `be2_periodic/docs/CONTINUOUS_BE2_FORCING_TERM_MAP.md`
- `be2_periodic/docs/FULL_BE2_EXACT_STATE_AUDIT_POLICY.md`
- `be2_periodic/src/experiments/BE2_continuous_forcing_full_be2_terms.m`
- `be2_periodic/src/experiments/BE2_residual_Q_full_continuous_forced_experiment.m`
- `be2_periodic/src/experiments/BE2_residual_momentum_full_continuous_forced_experiment.m`
- `be2_periodic/src/experiments/BE2_residual_coupled_full_continuous_forced_experiment.m`
- `be2_periodic/src/experiments/BE2_exact_state_truncation_residual_scaling.m`
- `be2_periodic/src/experiments/BE2_full_be2_forcing_term_diagnostics.m`
- `be2_periodic/src/experiments/BE2_full_be2_truncation_report_summary.m`
- `be2_periodic/tests/test_BE2_continuous_forcing_full_be2_terms.m`
- `be2_periodic/tests/test_BE2_residual_Q_full_continuous_forced_experiment.m`
- `be2_periodic/tests/test_BE2_residual_momentum_full_continuous_forced_experiment.m`
- `be2_periodic/tests/test_BE2_residual_coupled_full_continuous_forced_experiment.m`
- `be2_periodic/tests/test_BE2_exact_state_truncation_residual_scaling.m`
- `be2_periodic/tests/test_BE2_full_be2_forcing_term_diagnostics.m`
- `be2_periodic/tests/test_BE2_round27_no_production_runner.m`
- `be2_periodic/reports/codex_report_round_27.md`

## Full BE2 Continuous Forcing Term Map

The forcing is derived from the existing production residual in the `dt -> 0`
limit.  It is not the discrete exact-state residual from Round 25.

The discrete audit wrappers use midpoint forcing:

```text
R_Q_forced = R_Q_unforced - dt * f_Q(t_n + dt/2)
R_v_forced = R_v_unforced - dt * f_v(t_n + dt/2)
```

The exact state is then inserted into the forced residual.  Expected local
scaling is:

```text
||R_forced(U_exact)||      = O(dt^3)
||R_forced(U_exact)|| / dt = O(dt^2)
```

## Q Forcing Formula And Sign Convention

The Q continuous limit used in the audit is:

```text
R_Q/dt -> q_t
        + v . grad(q)
        + M(q) mu_plus(q)
        - M(q) mu_minus(q)
        - c kappa(v)^T . N(q)
```

Therefore:

```text
f_Q = q_t
    + v . grad(q)
    + M(q) mu_plus(q)
    - M(q) mu_minus(q)
    - c kappaTN(q,v)
```

## V Forcing Formula And Sign Convention

The temporary-velocity momentum continuous limit used in the audit is:

```text
R_v/dt -> rho_s v_t
        + rho_s v . grad(v)
        + grad(p)
        - c div(N mu_plus)
        + c div(N mu_minus)
        - 2 eta div(kappa+kappa^T)
        - c zeta I22/m0 div(kappa^T M4)
        - grad(Q) . mu_plus
        + grad(Q) . mu_minus
```

Therefore:

```text
f_v = rho_s v_t
    + rho_s v . grad(v)
    + grad(p)
    - c div(N mu_plus)
    + c div(N mu_minus)
    - 2 eta div(kappa+kappa^T)
    - c zeta I22/m0 div(kappa^T M4)
    - grad(Q) . mu_plus
    + grad(Q) . mu_minus
```

The `2 eta` factor comes from the midpoint split already present in the
production momentum residual.

## Exact-State Truncation Residual Audit

Smoke settings:

- `Nx = Ny = 4`
- `tn = 0.1`
- `dt_list = [1e-3, 5e-4, 2.5e-4, 1.25e-4]`
- `manufactured_q_amplitude = 1e-3`
- `radau_nq = 5`
- model: `full_be2_continuous_forced`

For each `dt`, the audit constructs exact
`q(tn-dt), q(tn), q(tn+dt), v(tn-dt), v(tn), p(tn)` and reconstructs:

```text
v_tilde_new = v_exact(tn+dt)
            + dt/(2*rho_s) * grad(p_exact(tn+dt) - p_exact(tn))
```

No Newton solve or trajectory runner is used.

## Residual Norms

```text
RQ_norm = [3.4425737e-11, 4.3034781e-12, 5.3795041e-13, 6.7247657e-14]
Rv_norm = [3.0808059e-10, 3.8516321e-11, 4.8149553e-12, 6.0189378e-13]
R_norm  = [3.0999803e-10, 3.8755992e-11, 4.8449133e-12, 6.0563881e-13]
```

Observed residual scaling orders:

```text
RQ_orders = [2.9999125, 2.9999580, 2.9999173]
Rv_orders = [2.9997660, 2.9998756, 2.9999416]
R_orders  = [2.9997678, 2.9998766, 2.9999413]
```

Residual divided by `dt` scaling:

```text
RQ_over_dt_orders = [1.9999125, 1.9999580, 1.9999173]
Rv_over_dt_orders = [1.9997660, 1.9998756, 1.9999416]
R_over_dt_orders  = [1.9997678, 1.9998766, 1.9999413]
```

Conclusion:

```text
residual_scaling_consistent_with_third_order_local_residual_smoke
```

This is a local truncation residual audit only.  It is not a full stability or
production-grade convergence validation.

## Projection Count, Q Margin, And Divergence

- `projection_count = [0, 0, 0, 0]`
- `forcing_projection_count = [0, 0, 0, 0]`
- minimum `q_distance_to_lower = 0.3326763008043946`
- `max_div_v_exact_l2 = 4.223858393125677e-18`
- `max_div_vprojected_l2 = 1.194818720003182e-18`

The audit stayed in the smooth interior regime; no qbar limiter/projection was
triggered.

## Term Diagnostics

At `t_mid = 0.1005`:

```text
Q_t_norm              = 0.003231943144984582
Q_advection_norm      = 1.658607376770322e-05
M_mu_plus_norm        = 0.02607972348227099
M_mu_minus_norm       = 0.00386782933233146
kappaN_norm           = 0.08744567281904073
f_Q_norm              = 0.06511936690653281

rho_v_t_norm          = 0.1272298654119885
v_advection_norm      = 2.870571273356008e-18
pressure_grad_norm    = 0.02404446392319581
divN_mu_plus_norm     = 0.007112060910092747
divN_mu_minus_norm    = 0.001053249991544589
viscous_norm          = 0.4688970939381432
divKM4_norm           = 0.01094093065148344
gradQ_mu_plus_norm    = 2.367250337365467e-08
gradQ_mu_minus_norm   = 2.148479235704266e-22
f_v_norm              = 0.4384739828850008
```

No term diagnostic was used as proof of convergence; these norms are recorded
to expose abnormal magnitudes or cancellations.

## No-Production Audit

Independent filesystem/text audits found:

- no forbidden production runner/stepper/production Newton-GMRES files
- no forbidden finite-difference or residual-differencing matvec hits in
  source/experiment/residual/JVP/solver paths
- no `BE_legendre_derivatives` or `BE_legendre_operators` calls in `src`
- no recent legacy `matlab/` file modifications
- fixture hashes unchanged

Round 27 test audit also reported:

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

## Forbidden Files

No forbidden residual/JVP formulas, fixtures, production runner/stepper files,
Dirichlet/LGL second-order paths, or legacy first-order MATLAB files were
modified.

## Test Results

Command run:

```matlab
startup_be2
run_all_tests_be2
```

Result:

```text
Running 147 BE2 tests...
All BE2 tests passed.
```

The new Round 27 tests passed:

- `test_BE2_continuous_forcing_full_be2_terms`
- `test_BE2_residual_Q_full_continuous_forced_experiment`
- `test_BE2_residual_momentum_full_continuous_forced_experiment`
- `test_BE2_residual_coupled_full_continuous_forced_experiment`
- `test_BE2_exact_state_truncation_residual_scaling`
- `test_BE2_full_be2_forcing_term_diagnostics`
- `test_BE2_round27_no_production_runner`

## Uncertainties

- This audit checks exact-state local truncation residual scaling, not a forced
  full BE2 solve.
- The manufactured field uses a small-amplitude smooth interior Q state; it
  does not test qbar projection/limiter behavior.
- The audit is smoke-scale (`Nx=Ny=4`) and should not be read as a large-grid
  production convergence result.

## Next Recommendations

1. Use this full continuous-forcing term map to build a forced full BE2
   manufactured solve, still experiment-only.
2. Keep pressure diagnostics separate from primary q/v metrics.
3. Compare forced full BE2 solve errors against the exact manufactured solution,
   not self-reference.
4. If velocity order is still low under forced full BE2 solve, audit signed
   residual term contributions and solver tolerance effects step by step.
