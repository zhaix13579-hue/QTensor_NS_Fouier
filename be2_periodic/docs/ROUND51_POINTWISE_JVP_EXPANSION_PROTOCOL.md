# Round 51 expanded pointwise JVP 协议

目标是把安全的局部 analytic JVP 项整理成 pointwise storage + pointwise apply。

本轮移动：

- Q residual `dq_new` mass block；
- momentum residual `rho_s * dv_tilde_new` mass block。

保留在原 matrix-free analytic path：

- FFT derivative terms；
- pressure/projection terms；
- advection derivatives；
- Q residual 中的 `M * DIplus(q_new,q_cur)[dq]`，因为当前 `Dmu_plus_jvp` 含有谱导数；
- `div_N_mu`、`div_kappaM4`、`gradQ_dot_mu` 等 mixed terms。

本轮允许：

```text
split_completeness = partial
```

但必须报告哪些项仍留在原路径。
