# Round 51 closure/M4tensor n≈32 parfor 协议

本协议用于 Round 51 的 closure/M4tensor 空间逐点并行 benchmark。

约束：

- 单点 closure 必须继续调用现有 `BE2_closure_single_Qmat`。
- 单点内部仍使用 `M4tensor_Q`、BFGS 和 Wolfe LineSearch。
- 只能改变不同 grid point 之间的执行方式。
- 默认不启用 parfor。
- benchmark 必须记录 pool startup 前后两种时间。

接口说明：

```text
物理目标 n=31 对应代码接口 Nx=Ny=32，即 32x32 Fourier grid。
```

验收：

```text
closure_rel_error <= 1e-12
failure_count_serial == failure_count_parallel
production_validated = false
```
