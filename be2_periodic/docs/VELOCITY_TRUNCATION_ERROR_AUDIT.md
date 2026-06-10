# Velocity Truncation Error Audit

This note audits the formal local truncation consistency of the projected
velocity update implied by `main.tex`.

## TeX Source

The second-order scheme in `main.tex` uses:

```text
rho_s (v_tilde^{n+1} - v^n)/dt
+ rho_s * vbar^{n+1/2} . grad(v_tilde^{n+1/2})
= - grad p^n + F^{n+1/2}
```

with:

```text
vbar^{n+1/2} = (3 v^n - v^{n-1}) / 2
v_tilde^{n+1/2} = (v_tilde^{n+1} + v^n) / 2
```

The pressure correction is:

```text
rho_s (v^{n+1} - v_tilde^{n+1}) / dt
+ (grad p^{n+1} - grad p^n) / 2 = 0
div v^{n+1} = 0
```

## Combined Velocity Equation

Adding the temporary-velocity equation and the pressure-correction equation
gives:

```text
rho_s (v^{n+1} - v^n)/dt
+ rho_s * vbar^{n+1/2} . grad(v_tilde^{n+1/2})
= F^{n+1/2} - grad((p^{n+1} + p^n)/2)
```

This is the equation seen by the projected velocity.

## Taylor Consistency

For a smooth exact velocity,

```text
v^n = v(t_{n+1/2}) - dt/2 v_t + dt^2/8 v_tt + O(dt^3)
v^{n-1} = v(t_{n+1/2}) - 3dt/2 v_t + 9dt^2/8 v_tt + O(dt^3)
```

Therefore:

```text
(3 v^n - v^{n-1})/2 = v(t_{n+1/2}) + O(dt^2)
```

If the projection correction is consistent with the pressure midpoint update,
then:

```text
v_tilde^{n+1} = v^{n+1} + O(dt^2)
```

and hence:

```text
(v_tilde^{n+1} + v^n)/2 = v(t_{n+1/2}) + O(dt^2)
```

For smooth pressure:

```text
(p^{n+1} + p^n)/2 = p(t_{n+1/2}) + O(dt^2)
```

Thus every explicitly midpointed velocity-equation factor is formally
second-order accurate in time.

## Answer

The projected velocity equation is formally second-order locally consistent,
assuming smooth fields and a consistent pressure correction.

This is only a local truncation consistency statement. It is not a stability
proof, not an error estimate, and not a numerical convergence verification.
