# FFT C++ Startup Mapping

The MATLAB startup layer maps the C++ first-order periodic FFT kernels as
follows.

| FFT C++ reference | MATLAB startup path |
|---|---|
| `compute_b_left_periodic` / `compute_b_right_periodic` | `BE2_residual_step1_periodic` |
| `compute_full_residual_periodic` | `BE2_residual_step1_periodic` as `left - right` |
| `analytic_jacobi_g_periodic` | `BE2_jvp_step1_periodic` |
| `step_periodic_full_newton` | `BE2_step1_startup_periodic` |
| `pressure_project_periodic` | `BE2_project_velocity_first_order` |

## Residual Structure

The startup residual freezes the closure at `q_old` and differentiates only
with respect to `q_new` and `v_tilde_new`.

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

The C++ reference is normalized with no separate `c`, `zeta`, `I22`, or `m0`
coefficients in the first-order model kernel.  The MATLAB startup follows that
reference for the step-1 route.  The second-order residual remains unchanged.

Round 33 keeps this normalized route as `fft_first_order_startup` and adds a
separate `full_parameter_first_order_startup` policy for full BE2 smoke
parameters.  The full-parameter path is not a replacement for this FFT mapping;
it is a second startup option with explicit `c/zeta/I22/m0` coefficients.

## JVP Policy

`BE2_jvp_step1_periodic` is analytic and uses the existing BE2 analytic
building blocks, including `BE2_Dmu_plus_jvp`, fixed old-time closure blocks,
and linear velocity operators.  The startup Newton/GMRES path applies this
operator directly.
