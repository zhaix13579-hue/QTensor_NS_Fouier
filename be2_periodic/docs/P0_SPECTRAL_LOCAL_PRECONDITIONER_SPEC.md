# P0 spectral-local 预条件器规范

P0 是 default-off 的近似右预条件器：

```text
P0^{-1} ≈ diag(P_Q^{-1}, P_v^{-1})
```

Q block 使用 Fourier Helmholtz-like inverse：

```text
(alpha_Q + dt * gamma_Q * |k|^2)^(-1)
```

velocity block 使用 projection-aware spectral inverse：

```text
project_k(r_v) / (rho_s + dt * eta * |k|^2)
```

重要边界：

- P0 不替代 exact analytic JVP；
- GMRES operator 仍是原 `op.apply`；
- P0 只作为 right preconditioner；
- zero mode 必须单独处理。
