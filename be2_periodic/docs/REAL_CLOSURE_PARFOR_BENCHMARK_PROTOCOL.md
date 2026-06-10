# 真实 closure parfor benchmark 协议

Round 49 已经实现 closure parfor prototype，但当时没有 parallel pool，
所以没有跑到真实 parfor。Round 50 会尝试启动或复用 parallel pool，
比较 serial closure 和 opt-in parfor closure。

benchmark 必须报告：

- parallel pool 是否可用或是否成功启动；
- requested worker count 和实际 worker count；
- pool startup time；
- serial closure time；
- 包含 pool startup 的 parfor closure time；
- 不包含 pool startup 的 parfor closure time；
- closure block relative error；
- serial 与 parallel failure count。

如果 pool 无法启动，这不是数学失败，必须报告为
`parallel_pool_unavailable` 或 `parallel_toolbox_unavailable`。

closure parfor 仍然保持 default-off。
