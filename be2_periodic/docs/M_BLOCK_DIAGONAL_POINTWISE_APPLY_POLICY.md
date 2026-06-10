# M-Block Diagonal Pointwise Apply Policy

If a tensor has the physical-space block diagonal form

```text
M = diag(M_1, M_2, ..., M_Ngrid),
```

then its action on any physical-grid vector field `w` is evaluated by local
small matrix products:

```text
y_i = M_i * w_i.
```

The source of `w` is irrelevant to this local multiplication step. `w` may come
from a local expression, an FFT derivative, a mixed analytic JVP stage, or a
closure tensor contraction. The tensor apply remains pointwise because `M` is
spatially block diagonal.

The helper `BE2_apply_pointwise_M_block_periodic` implements this policy without
building a global sparse or dense matrix.
