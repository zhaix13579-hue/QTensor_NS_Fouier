# Round 50 step-local cache 加固协议

Round 50 只加固 Round 49 已经显示有效的 step-local cache，不改变任何数值公式。
缓存作用域仍然限定在单个 time step 内。

必须检查：

- qbar 是否按当前 history state 正确缓存；
- closure blocks 和 residual context 是否被缓存；
- qbar derivatives 和 old-state derivatives 是否被缓存；
- qbar、dt、参数、网格变化时 dependency hash 是否变化；
- step 结束后 cache 是否失效；
- line-search candidate 和 Newton base state 不会误用旧的非线性缓存。

该缓存保持 default-off。审计通过后只能推荐 opt-in experimental profile，
不能变成默认 solver 行为。
