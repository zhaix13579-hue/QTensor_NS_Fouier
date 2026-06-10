# Round 23 Codex Report

## 1. 修改文件列表

No production code or formula file was modified.

No Round 04/05/06 residual formula was changed.  
No Round 10/11 analytic JVP formula was changed.

## 2. 新增文件列表

Docs:

- `be2_periodic/docs/VELOCITY_TRUNCATION_ERROR_AUDIT.md`
- `be2_periodic/docs/MOMENTUM_RESIDUAL_COEFFICIENT_AUDIT.md`
- `be2_periodic/docs/PRESSURE_PROJECTION_ORDER_AUDIT.md`
- `be2_periodic/docs/TEX_TO_CODE_MOMENTUM_MAP.md`

Tests:

- `be2_periodic/tests/test_BE2_momentum_residual_coefficient_audit.m`
- `be2_periodic/tests/test_BE2_pressure_projection_factor_two_audit.m`
- `be2_periodic/tests/test_BE2_velocity_truncation_audit_no_formula_change.m`

## 3. TeX Truncation Error Answer

From the second-order scheme in `main.tex`, the temporary velocity equation is:

```text
rho_s (v_tilde^{n+1} - v^n)/dt
+ rho_s * vbar^{n+1/2} . grad(v_tilde^{n+1/2})
= -grad p^n + F^{n+1/2}
```

with:

```text
vbar^{n+1/2} = (3v^n - v^{n-1})/2
v_tilde^{n+1/2} = (v_tilde^{n+1} + v^n)/2
```

The pressure correction is:

```text
rho_s (v^{n+1} - v_tilde^{n+1})/dt
+ (grad p^{n+1} - grad p^n)/2 = 0
```

Adding the two equations gives the projected velocity equation:

```text
rho_s (v^{n+1} - v^n)/dt
+ rho_s * vbar^{n+1/2} . grad(v_tilde^{n+1/2})
= F^{n+1/2} - grad((p^{n+1} + p^n)/2)
```

Taylor expansion gives:

```text
vbar^{n+1/2} = v(t_{n+1/2}) + O(dt^2)
v_tilde^{n+1/2} = v(t_{n+1/2}) + O(dt^2)
(p^{n+1}+p^n)/2 = p(t_{n+1/2}) + O(dt^2)
```

Answer: the projected velocity equation is formally second-order locally consistent, assuming smooth fields and a consistent correction. This is not a stability proof and not a numerical convergence proof.

## 4. Pressure Order Answer

Pressure `p` itself does not have to show second-order convergence for the projected velocity equation to be formally second-order.

Projection methods can produce pressure variables with lower observed order because pressure is a Lagrange multiplier and is gauge-defined up to a constant. The velocity equation sees:

```text
grad((p^{n+1}+p^n)/2)
```

not raw pressure error as a primary variable. Therefore pressure error and grad-pressure error should remain separate diagnostics, and pressure should not enter the default q/v combined norm.

## 5. Does Projection Force First-Order Velocity?

No. The TeX pressure correction does not naturally force projected velocity to be first order.

With:

```text
phi = (p^{n+1} - p^n)/2
```

the correction becomes:

```text
Delta phi = rho_s/dt * div(v_tilde)
v_new = v_tilde - dt/rho_s * grad(phi)
p_new = p_old + 2*phi
```

This is a Crank-Nicolson-style pressure correction. It is compatible with a formally second-order projected velocity equation. Low pressure order by itself does not imply low velocity order.

## 6. Momentum Residual Implementation Audit

Audited implementation:

- `be2_periodic/src/residual/BE2_residual_momentum_second_order_periodic.m`
- `BE2_advect_vfield_periodic.m`
- `BE2_pressure_gradient_periodic.m`
- `BE2_div_sym_kappa_periodic.m`
- `BE2_div_N_mu_periodic.m`
- `BE2_div_kappaM4_periodic.m`
- `BE2_gradQ_dot_mu_periodic.m`

The code implements:

```matlab
left = rho_s .* v_tilde_new ...
    + 0.5 * rho_s * dt .* adv_new ...
    - c * dt .* divN_Iplus ...
    - eta * dt .* visc_new ...
    - km4_coeff .* divKM4_new ...
    - dt .* gradQ_Iplus;

right = rho_s .* v_cur ...
    - 0.5 * rho_s * dt .* adv_cur ...
    - dt .* gradp ...
    - c * dt .* divN_mu_minus ...
    + eta * dt .* visc_cur ...
    + km4_coeff .* divKM4_cur ...
    - dt .* gradQ_mu_minus;

Rv = left - right;
```

with:

```matlab
km4_coeff = c*zeta*I22*dt/(2*m0)
```

This matches the TeX second-order residual form term by term.

## 7. Coefficient and Sign Findings

No likely velocity-order-lowering coefficient, sign, transpose, or midpoint factor error was found.

Specific checks:

- Inertia: `rho_s*v_tilde_new` and `rho_s*v_cur` matched.
- Advection: `+rho_s*dt/2` on the new side and `-rho_s*dt/2` on the old side matched.
- Pressure gradient: old-side `-dt*grad(p_cur)` matched; residual subtraction gives the correct sign.
- `div(N*mu)`: new-side `-c*dt*divN_Iplus` and old-side `-c*dt*divN_mu_minus` matched the residual arrangement.
- Viscosity: TeX has `2*eta` on the midpoint form; after midpoint split this becomes `eta*dt` on each side. Code matched.
- M4: TeX midpoint split gives `c*zeta*I22*dt/(2*m0)` on each side. Code matched.
- `grad(Q)*mu`: signs matched on both new and old chemical-potential terms.
- Projection: `Delta phi = rho_s/dt div(v_tilde)`, `v_new = v_tilde - dt/rho_s grad(phi)`, and `p_new = p_old + 2*phi` matched.

## 8. Tests Added

`test_BE2_momentum_residual_coefficient_audit`:

- checked required momentum residual coefficient/sign patterns: `15`
- missing patterns: `0`
- checked helper files: `6`
- missing helpers: `0`
- `km4` half factor present: `true`
- viscous midpoint eta split present: `true`

`test_BE2_pressure_projection_factor_two_audit`:

- checked required projection patterns: `10`
- missing patterns: `0`
- pressure factor two present: `true`
- representative `div_before_norm = 0.2525042342209881`
- representative `div_after_norm = 4.005859268864198e-17`
- representative pressure mean: `2.273736754432321e-13`
- `v3_change_norm = 0`

`test_BE2_velocity_truncation_audit_no_formula_change`:

- audit docs present: `4`
- TeX required pattern count: `4`
- production stepper files: `0`
- production solver files: `0`
- trajectory runner files: `0`
- forbidden matvec hits: `0`
- Dirichlet/LGL second-order files: `0`
- Legendre derivative hits: `0`
- residual mutation: `0`
- JVP mutation: `0`
- legacy recent files: `0`

## 9. No-Production / No-Formula-Change Audit

Command-line audit:

- Forbidden production stepper/solver/runner files found: `0`
- Forbidden production matvec text in `src/diagnostics`, `src/experiments`, `src/jvp`, `src/residual`, `src/solver`: `0`
- Legendre/LGL derivative calls under `be2_periodic/src`: `0`
- Legacy `matlab/` files modified on 2026-06-08: `0`

Fixture hashes unchanged:

- `BE2_coupled_directional_audit_case_v1.mat`: `80bb3e6973f7d11d833592a7049abcaa0d72145db6e3c0f3174eeff61a0055a7`
- `BE2_newton_projection_stress_diagnostics_case_v1.mat`: `320ef92c04d982360af68d376b740d413a0e572ce0afe594b46a539b9564b457`
- `BE2_newton_smoke_diagnostics_case_v1.mat`: `de422ab9e40896ff91b0d568c8faf1beafa26567a3de9bbd3ecc2ee47f7cf451`
- `BE2_newton_step_summary_case_v1.mat`: `a07f7694633b8d60bdbc37c5f58896ad888bfa950650cbcc30465fbaac0a1ea6`
- `BE2_picard_newton_step_comparison_case_v1.mat`: `f2dece4dee4f6abf4e71486160f962ad39330861888ffe4fa6eae371f799d687`
- `BE2_picard_smoke_diagnostics_case_v1.mat`: `a305d560778ffb0a7ea2e81abec6491e212c601b88e60c52dbfaa84058b0e3df`
- `BE2_residual_projection_stress_case_v1.mat`: `76f416e2b720c9ef1c518a6abb2b06823ec35c1411245c4d8e268a30d26ac8ad`
- `BE2_residual_regression_case_v1.mat`: `ced39508124b5528a059ec7e68fbe41a2c8191cb079ecc51e292b738a6a5e2ca`

## 10. 全部测试数量和结果

Executed:

```matlab
startup_be2
run_all_tests_be2
```

Result:

- `121` BE2 tests run.
- `121` passed.
- `0` failed.

## 11. Core Answers

1. From TeX truncation analysis, should projected `v` be formally second-order?

Yes. The combined projected velocity equation is locally second-order consistent.

2. Must pressure `p` itself be second-order?

No. Pressure may be lower order in a projection method. It must be diagnosed separately.

3. Does pressure projection naturally reduce velocity to first order?

No. The TeX pressure correction is compatible with second-order projected velocity.

4. Is the current implementation termwise consistent with the TeX momentum residual?

Yes, under the documented midpoint-split interpretation and the code convention that `BE2_div_sym_kappa_periodic` returns `div(kappa+kappa^T)`.

5. Did this audit find coefficient/sign/half-factor/transpose errors that could explain velocity order loss?

No.

## 12. Next Recommended Work

Since no formula error was found, the next priority should be:

1. Build a stronger independent reference, preferably not self-referenced against the same smoke stepper.
2. Add a manufactured-solution or forcing-based velocity accuracy experiment.
3. Add signed velocity residual term contribution audits, not just norm scaling.
4. Compare pressure-correction variants only after the independent reference is in place.

Velocity second-order convergence is still not numerically verified.
