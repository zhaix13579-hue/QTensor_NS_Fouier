# Manufactured Q/V/P Exact Fields Spec

The Round 25 exact fields are smooth, periodic, and small-amplitude.

## Q Field

The Q field uses the existing five-component trace-free convention:

```text
q1 = a1*cos(omega*t)*sin(x)*sin(y)
q2 = a2*sin(omega*t)*cos(x)*sin(y)
q3 = a3*cos(omega*t)*sin(x)*cos(y)
q4 = a4*sin(omega*t)*cos(x)*cos(y)
q5 = a5*cos(omega*t)*sin(2*x)*sin(y)
```

The default amplitudes are O(1e-2), keeping all eigenvalues well inside the
physical interval `(-1/3, 2/3)`.

## Velocity And Pressure

The velocity and pressure reuse the Round 24 pressure-correction manufactured
design:

```text
psi = A*cos(omega*t)*sin(x)*sin(y)
v1 = d_y psi
v2 = -d_x psi
v3 = A3*sin(omega*t)*sin(y)*cos(x)
p  = Ap*sin(omega*t)*cos(y)*sin(x), zero mean
```

The in-plane velocity is divergence-free by construction.  Pressure is
reported with gauge removed.

