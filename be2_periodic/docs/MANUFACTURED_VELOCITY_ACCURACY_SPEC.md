# Manufactured Velocity Accuracy Spec

Round 24 adds an independent velocity-only manufactured experiment. It does not
use the Newton smoke stepper as a reference and does not modify BE2 residual or
JVP formulas.

## Exact Fields

The manufactured velocity uses a periodic streamfunction:

```text
psi(t,x,y) = A cos(omega t) sin(x) sin(y)
v1 = d_y psi = A cos(omega t) cos(y) sin(x)
v2 = -d_x psi = -A cos(omega t) sin(y) cos(x)
v3 = A3 sin(omega t) sin(y) cos(x)
```

The in-plane velocity is exactly divergence-free:

```text
d_x v1 + d_y v2 = 0
```

The pressure is smooth and zero-mean:

```text
p(t,x,y) = Ap sin(omega t) cos(y) sin(x)
```

## Interfaces

```matlab
sol = BE2_manufactured_velocity_solution(t, ops, params, opts)
err = BE2_manufactured_velocity_error_norms(v_num, p_num, sol_ref, ops, params, opts)
```

The solution struct includes:

- `v`
- `p`
- `psi`
- `gradp`
- `div_v`
- `div_v_l2`
- `pressure_mean`
- `amplitudes`

This is a controlled projection/velocity diagnostic only. It does not claim
production-grade BE2 convergence.
