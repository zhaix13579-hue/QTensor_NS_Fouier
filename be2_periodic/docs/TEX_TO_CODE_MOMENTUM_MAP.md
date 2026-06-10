# TeX-to-Code Momentum Map

This map links the second-order TeX momentum residual to the current periodic
MATLAB implementation.

## Files

- TeX source: `main.tex`, second-order section around lines 1933-2027.
- Residual wrapper: `be2_periodic/src/residual/BE2_residual_momentum_second_order_periodic.m`
- Local operators:
  - `BE2_advect_vfield_periodic.m`
  - `BE2_pressure_gradient_periodic.m`
  - `BE2_div_sym_kappa_periodic.m`
  - `BE2_div_N_mu_periodic.m`
  - `BE2_div_kappaM4_periodic.m`
  - `BE2_gradQ_dot_mu_periodic.m`
- Projection:
  - `BE2_project_velocity_second_order.m`

## Term Map

| TeX term | Code path | Audit result |
| --- | --- | --- |
| `rho_s v_tilde^{n+1}` | `rho_s .* v_tilde_new` | matched |
| `rho_s v^n` | `rho_s .* v_cur` | matched |
| `dt*rho_s/2 vbar . grad(v_tilde)` | `+ 0.5*rho_s*dt.*adv_new` | matched |
| `-dt*rho_s/2 vbar . grad(v^n)` old side | `- 0.5*rho_s*dt.*adv_cur` | matched |
| `-dt grad(p^n)` old side | `- dt .* gradp` in `right`; residual subtracts it | matched |
| `-c dt div(Nbar I_+)` | `- c*dt.*divN_Iplus` | matched |
| `-c dt div(Nbar mu_minus)` old side | `- c*dt.*divN_mu_minus` in `right`; residual subtracts it | matched |
| `-eta dt div_sym(v_tilde)` | `- eta*dt.*visc_new` | matched after midpoint split |
| `+eta dt div_sym(v^n)` old side | `+ eta*dt.*visc_cur` | matched after midpoint split |
| `-c*zeta*I22*dt/(2*m0) div(kappa(v_tilde)^T M4bar)` | `- km4_coeff.*divKM4_new` | matched |
| `+c*zeta*I22*dt/(2*m0) div(kappa(v^n)^T M4bar)` old side | `+ km4_coeff.*divKM4_cur` | matched |
| `-dt grad(Qbar) . I_+` | `- dt.*gradQ_Iplus` | matched |
| `-dt grad(Qbar) . mu_minus` old side | `- dt.*gradQ_mu_minus` in `right`; residual subtracts it | matched |
| `Delta phi = rho_s/dt div(v_tilde)` | `rhs = (rho_s/dt)*div_before` | matched |
| `v_new = v_tilde - dt/rho_s grad(phi)` | component update in projection helper | matched |
| `p_new = p_old + 2 phi` | `p_new = p_old + 2*phi` | matched |

## Notes

`ctx.vbar`, `ctx.qbar_raw`, `ctx.qbar_proj`, `closure.N`, and `closure.M4` are
frozen-context quantities. The closure projection is not differentiated in the
analytic JVP and is not modified by this audit.

No formula mismatch was found in this pass. The next likely source of the low
velocity observed order is not an obvious sign or coefficient error in the
momentum residual wrapper.
