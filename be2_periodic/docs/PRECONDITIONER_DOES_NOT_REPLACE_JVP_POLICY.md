# preconditioner does not replace JVP policy

预条件器是近似逆，不是线性化算子。

禁止：

- 用 P0 apply 代替 exact JVP；
- 用 approximate preconditioner 改写 residual/JVP 公式；
- 用 preconditioned residual 作为 nonlinear residual；
- 因 P0 存在而放宽 GMRES 或 Newton tolerance。

审计字段：

```text
exact_jvp_unchanged = true
preconditioner_replaces_jvp = false
production_validated = false
```
