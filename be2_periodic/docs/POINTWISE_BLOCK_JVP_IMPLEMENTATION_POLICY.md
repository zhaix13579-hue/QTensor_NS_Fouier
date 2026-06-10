# Pointwise Block JVP Implementation Policy

Round 49 adds a conservative pointwise block prototype:

```text
BE2_build_pointwise_tensor_blocks_periodic
BE2_apply_pointwise_tensor_blocks_periodic
BE2_jvp_pointwise_block_equivalence_audit
```

Only the safest local mass blocks are moved into explicit pointwise storage in
this round:

- Q residual `dq_new` mass block;
- momentum residual `rho_s * dv_tilde_new` mass block.

FFT derivative terms, mixed derivative terms, closure-dependent stress terms,
and pressure/projection terms remain in the original analytic matrix-free JVP
path. The split is therefore reported as `partial`.

No production global sparse Jacobian is constructed. No finite-difference or
residual-differencing matvec is introduced.
