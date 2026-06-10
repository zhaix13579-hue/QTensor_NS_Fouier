# Preconditioner Block Structure for BE2

The Newton unknown is

```text
U = (q1,q2,q3,q4,q5,v1,v2,v3).
```

The analytic linearized system has the block form

```text
J = [ Jqq  Jqv
      Jvq  Jvv ].
```

Round 52 preconditioners are approximate. They do not replace the residual,
the exact analytic JVP, the pressure projection, or q admissibility checks.

The first candidate family focuses on block diagonal and projection-aware
velocity models. Coupled triangular and Schur-style models are kept as
design-only entries until their coupling and projection handling can be audited.
