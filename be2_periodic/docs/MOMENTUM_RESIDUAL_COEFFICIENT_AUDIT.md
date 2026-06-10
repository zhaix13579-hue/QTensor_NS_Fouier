# Momentum Residual Coefficient Audit

This note audits `BE2_residual_momentum_second_order_periodic.m` against the
second-order residual equation in `main.tex`.

## TeX Residual Equation

The residual form in `main.tex` is:

```text
rho_s v_tilde^{n+1}
+ dt*rho_s/2 * vbar . grad(v_tilde^{n+1})
- c*dt div(Nbar * I_+)
- eta*dt div(kappa(v_tilde^{n+1}) + kappa(v_tilde^{n+1})^T)
- c*zeta*I22*dt/(2*m0) div(kappa(v_tilde^{n+1})^T * M4bar)
- dt grad(Qbar) . I_+

= rho_s v^n
- dt*rho_s/2 * vbar . grad(v^n)
- dt grad(p^n)
- c*dt div(Nbar * mu_minus_bar)
+ eta*dt div(kappa(v^n) + kappa(v^n)^T)
+ c*zeta*I22*dt/(2*m0) div(kappa(v^n)^T * M4bar)
- dt grad(Qbar) . mu_minus_bar
```

## Code Coefficient Check

Current implementation:

```matlab
km4_coeff = params.c * params.zeta * params.I22 * params.dt / (2 * params.m0);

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

This matches the TeX residual form term by term under the convention that
`visc_new = div(kappa+kappa^T)`.

## Viscosity Factor

The continuous second-order equation writes:

```text
2 eta div(kappa^{n+1/2} + kappa^{T,n+1/2})
```

The midpoint expansion gives:

```text
2 eta * 1/2 [div_sym(v_tilde^{n+1}) + div_sym(v^n)]
= eta div_sym(v_tilde^{n+1}) + eta div_sym(v^n)
```

After moving terms into `left = right`, the code's `eta*dt` coefficient on both
new and old sides is therefore consistent. There is no missing factor of two in
the residual form, provided `BE2_div_sym_kappa_periodic` returns
`div(kappa+kappa^T)`, which it does.

## M4 Factor

The TeX momentum equation has:

```text
c*zeta*I22/m0 div(kappa_mid^T * M4bar)
```

With `kappa_mid = (kappa(v_tilde^{n+1}) + kappa(v^n))/2`, the residual form has:

```text
c*zeta*I22*dt/(2*m0)
```

on both the new-side and old-side M4 terms. The code's `km4_coeff` matches this.

## Answer

No sign, coefficient, transpose, or one-half-factor error was found in the
audited momentum residual wrapper.

This audit is algebraic and text/code based. It does not prove numerical
convergence.
