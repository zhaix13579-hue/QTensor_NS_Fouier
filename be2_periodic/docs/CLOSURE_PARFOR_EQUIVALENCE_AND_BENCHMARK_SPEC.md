# closure parfor 等价性与 benchmark 规范

比较对象：

```text
serial closure
strict parfor closure
```

比较字段：

- `M`
- `M_inv`
- `m4P`，当前 periodic closure 中对应 `N`
- `B`，当前 periodic closure 中按 `N` alias 处理

推荐逻辑：

```text
如果 n≈32 excluding-pool speedup > 1.2 且等价通过：
    只推荐 medium/large run 的 opt-in parfor
如果 including-pool 慢但 excluding-pool 有收益：
    只建议 persistent pool 或长运行
如果两者都慢：
    保持 experimental
```
