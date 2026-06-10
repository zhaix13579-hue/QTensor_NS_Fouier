# matrix-free FFT + pointwise block JVP 规范

Round 51 的 JVP 结构：

```text
JVP = original matrix-free FFT/mixed path
      with selected local terms represented by pointwise blocks
```

禁止：

- 构造 global sparse Jacobian；
- 构造 global dense Jacobian；
- 使用 finite-difference JVP；
- 使用 residual-differencing matvec；
- 漏掉 mixed derivative 项。

验收：

```text
jvp_rel_error <= 1e-10
uses_global_sparse = false
uses_finite_difference_jvp = false
```
