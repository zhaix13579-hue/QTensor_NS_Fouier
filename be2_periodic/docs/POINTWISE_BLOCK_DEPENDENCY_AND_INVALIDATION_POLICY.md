# pointwise block dependency 与失效策略

expanded pointwise JVP blocks 是 Newton-local 数据。

依赖：

- Newton base state `U_base`；
- step-local closure cache；
- `q_cur`；
- grid 与参数。

失效规则：

- Newton base state 改变时失效；
- step-local closure cache 改变时失效；
- grid、`dt` 或物理参数改变时失效；
- 不缓存 `JVP(dU)` 结果；
- 不缓存 GMRES Krylov vectors。
