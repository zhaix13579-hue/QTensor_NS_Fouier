# Q Admissibility Spec

Q is stored in five components:

```text
Q = [ 2/3*q1,       1/2*q3,          1/2*q4;
      1/2*q3,       q2 - 1/3*q1,     1/2*q5;
      1/2*q4,       1/2*q5,         -q2 - 1/3*q1 ]
```

The physical eigenvalue region is:

```text
sum(lambda_i) = 0
lambda_i > -1/3
lambda_i <  2/3
```

Round 01 implements the safer projected region:

```text
lambda_i >= -1/3 + epsilon
lambda_i <=  2/3 - 2*epsilon
sum(lambda_i) = 0
```

Projection must be done in eigenvalue variables, never by clipping
`q1,...,q5` or Q matrix entries.

Reference C++ routines:

```text
reference_Projection_method/src/mobility.cpp::projection2_qepsilon
reference_Projection_method/src/timestepper.cpp::newton_physical_line_search
```

`projection2_qepsilon` is used now. The Newton physical line search belongs
to a later Newton-GMRES round and is documented here only to distinguish it
from qbar projection.

