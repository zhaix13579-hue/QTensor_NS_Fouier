# right-preconditioned GMRES policy

Round 51 只允许右预条件：

```text
J P^{-1} z = -R
deltaU = P^{-1} z
```

要求：

- `J` 必须是原 exact analytic JVP；
- 不改变 nonlinear Newton stopping criterion；
- 不降低 GMRES tolerance；
- 比较 unpreconditioned 与 P0-preconditioned 的 iteration、linear residual、Newton residual 和 runtime。

结论分类：

- iteration 与 runtime 都下降：P0 promising；
- iteration 下降但 runtime 未下降：数学上可能有用，实现需优化；
- iteration 未下降：P0 不足或当前 smoke 不确定。
