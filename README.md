# BE2 Periodic C++ Core

这是从 MATLAB `be2_periodic` 移植出的最小可运行 C++ core 包。包内只保留核心数值代码、一个 smoke 示例和 CMake 配置。

## 依赖

- C++17 编译器
- Eigen3
- FFTW3
- CMake 3.16+

在 Homebrew 环境中，Eigen/FFTW 默认会从 `/opt/homebrew` 或 `/usr/local` 查找。

## 构建运行

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
./build/be2_core_smoke
```

当前这台机器没有安装 `cmake`，但同一批源码已用原工程 Makefile 通过编译和数值测试。

## 包含内容

- `include/be2/*.hpp`：核心 C++ API。
- `src/*.cpp`：closure、GMRES、FFTW 谱算子、化学势、coupling、residual、analytic JVP、Newton/GMRES solver。
- `examples/core_smoke.cpp`：3x3 小网格最小运行例子。
- `CMakeLists.txt`：构建静态库 `be2_periodic_core` 和示例程序 `be2_core_smoke`。

## 数值路径边界

- BFGS 和 line search 按 MATLAB 版本移植。
- GMRES 使用 MATLAB-like 残差语义：`relres = norm(b-A*x)/norm(b)`，`resvec` 未归一化，`iter=[outer inner]`。
- 生产 JVP 是解析 matrix-free JVP，不使用有限差分。
- 没有包含 MATLAB profiling/cache/report/batch-run 外壳。
