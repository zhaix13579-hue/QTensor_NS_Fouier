# Pressure Projection Order Audit

This note audits what the second-order pressure correction implies for pressure
and projected velocity.

## TeX Pressure Correction

The second-order correction in `main.tex` is:

```text
rho_s (v^{n+1} - v_tilde^{n+1}) / dt
+ (grad p^{n+1} - grad p^n) / 2 = 0
div v^{n+1} = 0
```

Let:

```text
phi = (p^{n+1} - p^n)/2
```

Then:

```text
v^{n+1} = v_tilde^{n+1} - dt/rho_s * grad(phi)
Delta phi = rho_s/dt * div(v_tilde^{n+1})
p^{n+1} = p^n + 2 phi
```

This is exactly the factor-two pressure update used by the current periodic
smoke projection helper.

## Pressure Accuracy

Projection methods often produce pressure variables with lower observed order
than velocity. This can happen because the pressure is a Lagrange multiplier,
is gauge-defined up to a constant, and can be affected by the pressure
correction equation differently from the velocity.

The pressure itself does not have to be second-order for the projected velocity
equation to be formally second-order consistent. The velocity equation sees the
midpoint pressure-gradient combination:

```text
grad((p^{n+1} + p^n)/2)
```

not pressure error as a standalone norm.

## Consequence for Experiments

Pressure error should be reported separately:

- zero-mean pressure error
- pressure-gradient error
- pressure gauge shift

It should not enter the default q/v combined convergence norm. A low pressure
order does not automatically imply low velocity order.

## Answer

The pressure correction does not naturally force the projected velocity to be
only first order. The projected velocity can be formally second-order
consistent even when pressure itself has lower observed order.
