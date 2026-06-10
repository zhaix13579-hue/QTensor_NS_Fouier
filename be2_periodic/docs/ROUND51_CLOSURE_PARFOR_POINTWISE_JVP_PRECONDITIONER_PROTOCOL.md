# Round 51 总协议

本轮包含三个阶段：

1. closure/M4tensor strict parfor 与 n≈32 benchmark；
2. expanded pointwise tensor-block JVP 与等价性审计；
3. P0 spectral-local right preconditioner smoke prototype。

顺序要求：

- Stage C 只有在 Stage A、B 等价性通过后才做运行 smoke；
- 若 Stage A 或 B 失败，Stage C 只保留设计文档。

全局边界：

```text
no formula changes
no tolerance loosening
no finite-difference JVP
no residual-differencing matvec
pressure_diagnostic_only = true
production_validated = false
```
