# Round 51 closure/M4tensor n≈32 parfor benchmark

本 benchmark 使用严格逐点 closure parfor 路径；单点仍调用原 `M4tensor_Q`、BFGS 和 Wolfe LineSearch。

- `recommendation`: recommend_for_medium_large_opt_in
- `reason`: parfor_backend_completed
- `interface_note`: 物理目标 n=31 对应代码接口 Nx=Ny=32，即 32x32 Fourier grid。
- `production_validated`: false
- `pressure_diagnostic_only`: true

| grid | workers | pool | serial | parfor excl pool | speedup excl pool | rel_error | pass | recommendation |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 16 | 2 | 1 | 1.047630833333333 | 1.568842916666666 | 0.6677729313775043 | 0 | 1 | keep_experimental_overhead_dominant |
| 32 | 2 | 1 | 1.749324916666667 | 1.06992125 | 1.635003432885053 | 0 | 1 | recommend_for_medium_large_opt_in |
| 16 | 4 | 1 | 0.5230629583333334 | 2.462313416666667 | 0.2124274492405702 | 0 | 1 | keep_experimental_overhead_dominant |
| 32 | 4 | 1 | 1.797853 | 1.450454916666667 | 1.239509742317051 | 0 | 1 | recommend_for_medium_large_opt_in |
