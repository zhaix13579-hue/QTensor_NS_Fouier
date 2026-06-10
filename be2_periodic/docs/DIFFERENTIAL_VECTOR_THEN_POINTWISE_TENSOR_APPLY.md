# Differential Vector Then Pointwise Tensor Apply

Round 52 uses a two-stage rule for tensor-weighted differential JVP terms:

1. Compute the analytic differential vector on the physical grid.
2. Apply the pointwise tensor blocks at each grid point.

For `M*DIplus(dq)`, this is:

```text
DIplus_dq = BE2_jvp_Iplus_periodic(...)
M_DIplus = BE2_apply_pointwise_M_block_periodic(M, DIplus_dq)
```

The FFT derivative operator is still matrix-free. Only the multiplication by
the physical-space tensor blocks is moved to the pointwise helper.
