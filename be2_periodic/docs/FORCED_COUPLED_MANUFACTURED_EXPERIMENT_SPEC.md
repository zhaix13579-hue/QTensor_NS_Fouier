# Forced Coupled Manufactured Experiment Spec

Round 25 adds an experiment-only manufactured forcing framework for the
periodic second-order BE2 smoke tools.  It is not a production stepper, not a
trajectory runner, and not a change to the residual or analytic JVP formulas.

## Core Idea

For a smooth exact manufactured sequence, evaluate the existing unforced
coupled residual at exact history and exact unknown:

```text
R_exact = R_unforced(U_exact; q^n, q^{n-1}, v^n, v^{n-1}, p^n)
```

The experiment forcing is defined as this discrete residual:

```text
forcing.R = R_exact
R_forced(U) = R_unforced(U) - forcing.R
```

Since the forcing is independent of `U`, the derivative of the forced residual
is exactly the existing analytic JVP:

```text
D R_forced(U)[dU] = D R_unforced(U)[dU]
```

## Scope

The framework checks that an independent exact Q/v/p sequence can be made an
exact root of a forced smoke residual, that the forced wrapper preserves the
analytic matrix-free JVP path, and that the pressure projection recovers the
manufactured projected velocity.

Because the forcing is a discrete residual forcing, errors may fall to solver
or roundoff level.  Such results are useful for validating the wrapper and
solver plumbing, but they are not a production-grade temporal convergence
claim.

