# Codex Report Round 37

## 1. Summary

Round 37 adds a production-candidate periodic BE2 solver workflow:

```text
initial state
  -> full-parameter first-order startup
  -> second-order periodic stepper
  -> closure diagnostics
  -> Newton/GMRES diagnostics
  -> second-order pressure projection
  -> lightweight output
```

This is a production-candidate periodic solver interface. It is not yet a fully production-validated solver.

No verified numerical formula was intentionally changed. The new workflow is a thin integration layer around the existing residual, analytic JVP, startup, closure, Newton/GMRES, and projection components.

## 2. Modified Files

- `src/solver/BE2_step_periodic_second_order.m`
  - normalized the production-candidate second-order stepper around the existing `BE2_step2_newton_smoke` two-output interface.
  - added accepted-step diagnostics: success/reason, Newton/GMRES counts, residual reduction, q margin, projection divergence, pressure mean, closure summary, analytic-JVP flag, second-order-projection flag, runtime.
  - fixed the wrapper so it reads `step_info` from the second output of `BE2_step2_newton_smoke`.
- `src/solver/BE2_run_periodic_case.m`
  - added initial-state failure classification so invalid q starts return `q_inadmissible_initial_state`.
  - integrates startup, repeated second-order steps, diagnostics, failure policy, summary, and optional lightweight save.

## 3. New Files

Documentation:

- `docs/PERIODIC_SOLVER_WORKFLOW_SPEC.md`
- `docs/PRODUCTION_CANDIDATE_STEPPER_POLICY.md`
- `docs/PERIODIC_RUNNER_DIAGNOSTICS_SPEC.md`
- `docs/PERIODIC_SOLVER_FAILURE_POLICY.md`
- `docs/PERIODIC_SOLVER_OUTPUT_POLICY.md`

Solver/runner:

- `src/solver/BE2_make_periodic_solver_options.m`
- `src/solver/BE2_make_periodic_initial_state.m`
- `src/solver/BE2_collect_step_diagnostics.m`
- `src/solver/BE2_periodic_solver_summary.m`
- `src/solver/BE2_save_periodic_run_lightweight.m`

Examples:

- `examples/run_BE2_periodic_short_case.m`
- `examples/run_BE2_periodic_solver_smoke.m`

Tests:

- `tests/test_BE2_make_periodic_solver_options.m`
- `tests/test_BE2_make_periodic_initial_state.m`
- `tests/test_BE2_step_periodic_second_order.m`
- `tests/test_BE2_run_periodic_case_smoke.m`
- `tests/test_BE2_periodic_solver_diagnostics.m`
- `tests/test_BE2_periodic_solver_failure_policy.m`
- `tests/test_BE2_round37_no_formula_change.m`

Report:

- `reports/codex_report_round_37.md`

## 4. Solver Options

New entry:

```matlab
opts = BE2_make_periodic_solver_options(...)
```

Required fields are present:

```text
Nx, Ny, dt, T, num_steps, startup_policy, closure_mode,
newton_tol, newton_abs_tol, gmres_tol, gmres_maxit,
max_newton_iter, q_line_search_enabled, residual_line_search_enabled,
output_stride, save_lightweight, stop_on_closure_failure,
stop_on_newton_failure, stop_on_q_inadmissible,
pressure_zero_mean, record_closure_diagnostics
```

Default policy:

```text
startup_policy = full_parameter_first_order_startup
closure_mode = production
q_line_search_enabled = true
residual_line_search_enabled = true
pressure_zero_mean = true
record_closure_diagnostics = true
save_lightweight = true
production_candidate = true
production_validated = false
pressure_diagnostic_only = true
uses_finite_difference_jvp = false
uses_residual_differencing_matvec = false
```

The user-facing options are mapped to the existing tested names:

```text
max_newton_iter -> newton_smoke_max_iter
newton_tol -> newton_smoke_res_tol
residual_line_search_enabled -> newton_smoke_require_monotone
residual_line_search_enabled -> newton_require_residual_decrease
step1_startup_formula = full_parameter_first_order
```

## 5. Initial State Cases

New entry:

```matlab
state0 = BE2_make_periodic_initial_state(ops, params, opts)
```

Supported smooth periodic cases:

```text
case_01_near_isotropic_smooth
case_02_velocity_vortex_smooth
case_03_mixed_qv_smooth
```

Failure-policy case:

```text
invalid_q_for_failure
```

Output includes:

```text
q_cur, v_cur, p_cur, t_cur, step, metadata
```

The smoke tests confirm finite fields, q admissibility, zero-mean pressure, and projected initial velocity divergence at small-grid scale.

## 6. Startup Integration

The runner uses:

```matlab
BE2_step1_full_parameter_startup_periodic
```

The default startup is not the legacy smoke startup. The startup path remains the already-tested full-parameter first-order startup with analytic step-1 JVP.

## 7. Second-Order Stepper

New entry:

```matlab
[state_new, step_info] = BE2_step_periodic_second_order(state_old, ops, params, opts)
```

The stepper requires second-order history:

```text
q_prev, q_cur, v_prev, v_cur, p_cur, t_cur, step
```

It does not reimplement formulas. It calls:

```text
BE2_make_Q_residual_context_periodic
BE2_step2_newton_smoke
```

The accepted step returns:

```text
success
reason
newton_iterations
gmres_iterations
initial_residual_norm
final_residual_norm
residual_reduction_ratio
q_admissible
q_margin_min
qbar_projection_count
div_before_projection
div_after_projection
pressure_mean
closure
used_analytic_jvp
used_second_order_projection
runtime
```

## 8. Periodic Runner

New entry:

```matlab
[result, run_info] = BE2_run_periodic_case(opts)
```

Returned `result`:

```text
final_state
saved_states_light
history
summary
```

Returned `run_info`:

```text
success
reason
num_steps_completed
max_residual_reduction_ratio
max_div_after_projection
min_q_margin
max_closure_iter
max_closure_grad_norm
closure_failure_count
newton_failure_count
runtime_total
```

The runner stops clearly on configured closure, Newton, q-admissibility, or projection-divergence failure.

## 9. Closure Diagnostics

The production closure path remains:

```text
BE2_closure_from_qbar_periodic
  -> BE2_closure_single_Qmat
  -> M4tensor_Q
  -> bfgs
  -> LineSearch
  -> quasi_entropy4
```

Round 37 propagates the Round 36 closure diagnostics:

```text
max_closure_iter
max_closure_grad_norm
closure_failure_count
closure_reset_count
closure_line_search_failure_count
closure_invalid_direction_count
min_distance_to_lower
min_distance_to_upper
```

No closure solver replacement was introduced.

## 10. Newton/GMRES Diagnostics

The stepper and runner record:

```text
newton_iterations
gmres_iterations
initial_residual_norm
final_residual_norm
residual_reduction_ratio
used_analytic_jvp
```

The analytic JVP path remains the tested Newton/GMRES proposal path. No finite-difference JVP or residual-differencing matvec was introduced.

## 11. Q, Projection, And Pressure Diagnostics

Recorded q/projection/pressure diagnostics:

```text
q_admissible
q_margin_min
qbar_projection_count
div_before_projection
div_after_projection
pressure_mean
```

Pressure is normalized to zero mean when `opts.pressure_zero_mean = true`. Pressure remains diagnostic-only and is not part of the primary q/v combined L2 pass/fail policy.

## 12. Failure Policy

Implemented and tested:

- invalid initial q returns `q_inadmissible_initial_state`;
- `max_newton_iter = 0` returns startup/Newton failure, not fake success;
- forced closure failure returns `closure_failure:*`;
- failed runs retain finite output state when a finite prior state exists;
- failure reasons are exposed through `run_info.reason`.

## 13. Lightweight Output Policy

New writer:

```matlab
path = BE2_save_periodic_run_lightweight(result, opts)
```

Default saved content:

```text
saved_states_light
history
summary
public options
params summary
```

Each saved state contains only:

```text
q_cur, v_cur, p_cur, time, step
```

The default writer does not save heavy closure blocks, dense JVP matrices, or GMRES Krylov vectors.

## 14. Smoke Run Result

Command:

```matlab
cd('/Users/haixin/Desktop/project_root/be2_periodic')
startup_be2
opts = BE2_make_periodic_solver_options(struct( ...
    'Nx', 4, 'Ny', 4, 'num_steps', 3, 'save_lightweight', false));
[result, info] = BE2_run_periodic_case(opts);
```

Observed:

```text
success = 1
reason = completed
num_steps_completed = 3
history length = 4
final_step = 3
max_residual_reduction_ratio = 3.1404e-14
max_div_after_projection = 1.5642e-07
min_q_margin = 0.3095
max_closure_iter = 8
max_closure_grad_norm = 8.3852e-07
closure_failure_count = 0
newton_failure_count = 0
```

## 15. No-Formula-Change Audit

Round 37 audit result:

```text
residual_mutation_inf = 0
jvp_mutation_inf = 0
startup_jvp_relative_error = 2.669846050712986e-11
bfgs_same = 1
linesearch_same = 1
quasi_entropy4_same = 1
production_candidate = 1
production_validated = 0
```

The new solver files are integration wrappers and diagnostics/output helpers. They do not modify the Round 04/05/06 residual formulas, Round 10/11 analytic JVP formulas, full-parameter startup formulas, or the MATLAB BFGS + LineSearch closure path.

## 16. Forbidden Files And Paths

Not modified:

```text
Round 04/05/06 second-order residual formulas
Round 10/11 analytic JVP formulas
full-parameter startup residual/JVP formulas
closure BFGS + LineSearch math path
L2 verification fixtures/reports
../matlab reference project
Dirichlet/LGL paths
```

Full-suite guardrails also reported:

```text
forbidden_matvec_hit_count = 0
dirichlet_second_order_file_count = 0
legendre_derivative_hit_count = 0
legacy_recent_file_count = 0
```

## 17. Tests

Targeted Round 37 tests run:

```text
test_BE2_make_periodic_solver_options
test_BE2_make_periodic_initial_state
test_BE2_step_periodic_second_order
test_BE2_run_periodic_case_smoke
test_BE2_periodic_solver_diagnostics
test_BE2_periodic_solver_failure_policy
test_BE2_round37_no_formula_change
```

All targeted tests passed.

Full suite command:

```matlab
cd('/Users/haixin/Desktop/project_root/be2_periodic')
startup_be2
results = run_all_tests_be2();
fprintf('TEST_COUNT=%d\n', numel(fieldnames(results)));
```

Full suite result:

```text
Running 207 BE2 tests...
All BE2 tests passed.
TEST_COUNT=207
```

## 18. Uncertainties

- This is only small-grid production-candidate workflow validation, not long-time or large-scale production validation.
- Pressure remains diagnostic-only; no primary pressure accuracy claim was added.
- The runner uses the existing Newton smoke stepper internally as the verified thin wrapper target. A future round may rename/mature that inner helper after a separate production-readiness decision.
- Existing historical no-production tests still report zero legacy production stepper/runner files because they guard older forbidden names and paths. Round 37 adds explicitly named production-candidate periodic interfaces instead.

## 19. Suggested Next Round

- Add a slightly larger but still bounded periodic workflow smoke case, for example `Nx=Ny=8` with a small step count.
- Add optional CSV/Markdown export for `history` and `run_info`.
- Decide whether to update the project maturity map so it has a distinct `production_candidate_periodic_solver` status without implying fully production-validated readiness.
- Add a controlled restart/load test for the lightweight MAT output.
