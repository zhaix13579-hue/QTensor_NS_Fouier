# Codex Report Round 28

## Scope

Round 28 connects the user-provided first-order periodic Fourier/FFT code as
the preferred step-1 startup path for `be2_periodic`.  It does not modify the
second-order residual/JVP formulas, add a production trajectory runner, add a
production stepper, or run large/long simulations.

## Modified Files

No existing production residual, production JVP, fixture, production solver,
production stepper, trajectory runner, or legacy MATLAB file was modified.

## New Files

- `be2_periodic/docs/FIRST_ORDER_STARTUP_FROM_FFT_CPP_SPEC.md`
- `be2_periodic/docs/STEP1_STARTUP_PRESSURE_POLICY.md`
- `be2_periodic/docs/FFT_CPP_STARTUP_MAPPING.md`
- `be2_periodic/src/startup/BE2_project_velocity_first_order.m`
- `be2_periodic/src/startup/BE2_residual_step1_periodic.m`
- `be2_periodic/src/startup/BE2_jvp_step1_periodic.m`
- `be2_periodic/src/startup/BE2_step1_startup_periodic.m`
- `be2_periodic/src/startup/BE2_make_startup_history_from_step1.m`
- `be2_periodic/tests/test_BE2_project_velocity_first_order.m`
- `be2_periodic/tests/test_BE2_residual_step1_periodic_smoke.m`
- `be2_periodic/tests/test_BE2_step1_startup_periodic.m`
- `be2_periodic/tests/test_BE2_make_startup_history_from_step1.m`
- `be2_periodic/tests/test_BE2_startup_pressure_policy.m`
- `be2_periodic/tests/test_BE2_startup_no_formula_change.m`
- `be2_periodic/reports/codex_report_round_28.md`

## FFT First-Order Project Path

The user-provided FFT project was found as an already-unpacked directory:

```text
/home/zhx/Desktop/project_root/fft
```

No `fft(1).zip` file was present at the checked depth; the actual readable
reference path is the `fft/` directory.

Reviewed reference files:

- `fft/src/common/model_kernels.cpp`
- `fft/src/common/model_kernels.hpp`
- `fft/src/main_periodic_fft.cpp`
- `fft/docs/MATLAB_CPP_COMPARISON.md`
- `fft/docs/NUMERICAL_METHODS.md`
- `fft/docs/SOLVER_NOTES.md`
- `fft/tests/matlab_generators/dump_one_step_tests_periodic.m`

## FFT-To-MATLAB Mapping

| FFT C++ reference | BE2 MATLAB startup layer |
|---|---|
| `compute_b_left_periodic` / `compute_b_right_periodic` | `BE2_residual_step1_periodic` |
| `compute_full_residual_periodic` | `BE2_residual_step1_periodic` as `left - right` |
| `analytic_jacobi_g_periodic` | `BE2_jvp_step1_periodic` |
| `step_periodic_full_newton` | `BE2_step1_startup_periodic` |
| `pressure_project_periodic` | `BE2_project_velocity_first_order` |

The new startup state is:

```text
q_prev = q^0
q_cur  = q^1
v_prev = v^0
v_cur  = v^1
p_cur  = p^1
t_cur  = t^0 + dt
step   = 1
```

## One-Step Startup Residual

The residual freezes `closure_old` at `q_old`, uses implicit
`mu_plus(q_new)`, explicit `mu_minus(q_old)`, explicit pressure `p_old`, and
solves for `[q_new, v_tilde_new]`.

```text
R_Q =
  q_new
  + dt M_old mu_plus(q_new)
  - dt kappa(v_tilde_new)^T N_old
  + dt v_tilde_new . grad(q_old)
  - q_old
  - dt M_old mu_minus(q_old)

R_v =
  rho_s v_tilde_new
  - dt div(N_old mu_plus(q_new))
  - dt div(kappa(v_tilde_new)^T M4_old)
  + rho_s dt v_old . grad(v_tilde_new)
  - 2 eta dt div(kappa(v_tilde_new)+kappa(v_tilde_new)^T)
  - dt grad(q_old) . mu_plus(q_new)
  - rho_s v_old
  + dt grad(p_old)
  + dt div(N_old mu_minus(q_old))
  + dt grad(q_old) . mu_minus(q_old)
```

The C++ first-order kernel has normalized coupling coefficients: it does not
carry separate `c`, `zeta`, `I22`, or `m0` factors.  The MATLAB startup follows
that reference for step 1.  The second-order BE2 residual is unchanged.

## Pressure Projection Policy

Startup-only first-order projection:

```text
Delta phi = rho_s/dt * div(v_tilde)
v_new = v_tilde - dt/rho_s * grad(phi)
p_new = p_old + phi
```

This remains separate from the second-order projection:

```text
p_new = p_old + 2*phi
```

Round 28 tests check both formulas and verify that the pressure factors are not
mixed.

## JVP Status

`BE2_jvp_step1_periodic` is fully connected for the startup residual.  It
differentiates only `[q_new, v_tilde_new]`, with old state and closure fixed.
The startup Newton/GMRES path uses this analytic JVP through `op.apply`.

JVP audit result:

```text
step1 JVP relative audit error = 2.428913270097783e-11
```

The audit perturbation is test-only.  The startup path itself uses the analytic
operator.

## Step-1 Startup Test Results

Small grid:

```text
Nx = Ny = 4
dt = 1e-5
```

`test_BE2_step1_startup_periodic`:

```text
initial_residual_norm    = 1.258139807150345e-05
final_residual_norm      = 7.069548511865410e-14
residual_reduction_ratio = 5.619048433001861e-09
newton_iterations        = 1
gmres_iterations         = 4
div_before_projection    = 0.2341297653662472
div_after_projection     = 8.457093067546549e-09
pressure_mean            = -2.415845301584341e-13
q_distance_to_lower      = 0.3103835986734353
used_first_order_projection = true
used_analytic_jvp           = true
source = fft_first_order_startup
```

`test_BE2_project_velocity_first_order`:

```text
first_order_pressure_update_factor = 1
first_order_div_after              = 3.024593730708204e-17
second_order_div_after             = 3.024593730708204e-17
pressure_factor_difference_norm    = 27345.56636824332
v3_change_norm                     = 0
pressure_mean                      = 0
```

## Startup Then Second-Order Smoke Step

`test_BE2_make_startup_history_from_step1` confirms the startup history can be
fed directly into `BE2_step2_newton_smoke`:

```text
startup_final_residual_norm      = 7.069548511865410e-14
startup_div_after_projection     = 8.457093067546549e-09
step2_initial_residual_norm      = 0.2566829779762796
step2_final_residual_norm        = 4.850490175794519e-17
step2_residual_reduction_ratio   = 1.889681276895096e-16
step2_div_after_projection       = 4.283907529504373e-09
step2_q_admissible               = true
```

## Relationship To Old Smoke Startup

The older helpers remain available:

- `BE2_make_first_order_startup_state`
- `BE2_step1_startup_newton_smoke`

They are now legacy smoke/fallback helpers.  The preferred formal step-1
startup method is:

```text
BE2_step1_startup_periodic
```

## No-Production / No-FD / No-Legacy Audit

Round 28 audit results:

```text
production_stepper_file_count      = 0
production_solver_file_count       = 0
trajectory_runner_file_count       = 0
dirichlet_second_order_file_count  = 0
forbidden_matvec_hit_count         = 0
legendre_derivative_hit_count      = 0
residual_mutation_inf              = 0
jvp_mutation_inf                   = 0
legacy_recent_file_count           = 0
fft_reference_path_exists          = true
```

Independent command-line audits also found:

- no forbidden production runner/stepper/production Newton-GMRES files
- no forbidden startup/source matvec text
- no `BE_legendre_derivatives` or `BE_legendre_operators` calls in `src`
- no modified `matlab/` legacy files
- fixture hashes unchanged

## Forbidden Files

No forbidden files were modified:

- no Round 04/05/06 residual formula changes
- no Round 10/11 analytic JVP formula changes
- no fixture changes
- no production trajectory runner
- no production second-order stepper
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
Running 153 BE2 tests...
All BE2 tests passed.
```

New Round 28 tests passed:

- `test_BE2_project_velocity_first_order`
- `test_BE2_residual_step1_periodic_smoke`
- `test_BE2_step1_startup_periodic`
- `test_BE2_make_startup_history_from_step1`
- `test_BE2_startup_pressure_policy`
- `test_BE2_startup_no_formula_change`

## Uncertainties

- The FFT C++ first-order kernel is normalized and lacks explicit `c`, `zeta`,
  `I22`, and `m0` parameters.  The new MATLAB startup follows that reference
  for step 1; broader parameterized first-order alignment can be audited later
  if needed.
- The new startup is validated on small smoke grids only.
- Existing convergence smoke helpers still use their older startup policy
  unless explicitly switched to `BE2_step1_startup_periodic`.

## Next Recommendations

1. Add an option in the convergence experiment layer to select
   `startup_policy = "fft_first_order_startup"`.
2. Re-run the velocity-focused convergence diagnostics using the new startup
   policy and independent references.
3. If velocity order remains low, continue with the forced full BE2 solve path
   suggested after Round 27 rather than modifying second-order residual/JVP
   formulas.
