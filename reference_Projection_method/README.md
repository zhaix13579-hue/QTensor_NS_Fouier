# C++/Eigen Port

This directory now contains the C++/Eigen port of the MATLAB
Legendre-Dirichlet reference solver.

## Current Scope

Implemented and smoke-tested:

- `quasi_entropy4`
- `LineSearch`
- `bfgs`
- `M4tensor_Q`
- Legendre-Gauss-Lobatto nodes, weights, and derivative matrices
- Legendre-Dirichlet discretization metadata
- Dirichlet boundary values and harmonic extension
- normal, parallel, and tangent + 45 degree anchoring boundary values
- quasi-entropy checks, `nu_plus`, `dnu_plus`, and `mu_minus`
- mobility assembly
- first-order and second-order Newton/GMRES time stepping
- steady-state early stopping matching the `anchoring_*` MATLAB projects
- reference-solution driver

## Fidelity Rule

The code is organized by module: public headers are directly under `include/`,
and implementations are directly under `src/`. Closely related routines are
kept together, for example BFGS and line search are both in `src/optimize.cpp`,
energy terms are in `src/physics.cpp`, and the eigenvalue projection used by
mobility assembly is in `src/mobility.cpp`.

## Build

```sh
cmake -S . -B build
cmake --build build --config Release --target \
    qtensor_defect_wors_diagonal \
    qtensor_defect_radial_hedgehog \
    qtensor_defect_double_half \
    qtensor_defect_wors_diagonal_vertical \
    qtensor_defect_wors_diagonal_vertical_matched \
    qtensor_self_tests
```

Run with optional environment overrides:

```sh
REFERENCE_N=4 FINAL_TIME=0.1 REFERENCE_NT=1 ./build/qtensor_defect_double_half
```

At startup, each `qtensor_*` run target prints the resolved spatial, time,
model, Newton, GMRES, projection, quadrature, anchoring, steady-stop, and
parallel parameters.

The same binary can also be switched with `REFERENCE_ANCHORING=normal`,
`REFERENCE_ANCHORING=parallel`, `REFERENCE_ANCHORING=tangent_ccw45`, or
`REFERENCE_ANCHORING=radial_defect`.  The in-plane boundary-normal anchoring can
also be selected with `REFERENCE_ANCHORING=vertical`.

Steady-stop parameters match the MATLAB `anchoring_*` projects:

- `REFERENCE_ENABLE_STEADY_STOP`
- `REFERENCE_STEADY_Q_REL_TOL`
- `REFERENCE_STEADY_ENERGY_REL_TOL`
- `REFERENCE_STEADY_PATIENCE`
- `REFERENCE_STEADY_MIN_STEPS`
- `REFERENCE_NEWTON_ABS_TOL`

To enable parallel mobility assembly:

```sh
REFERENCE_PARALLEL_M4TENSOR=1 REFERENCE_PARALLEL_WORKERS=4 ./build/qtensor_defect_double_half
```

When OpenMP is available, `REFERENCE_PARALLEL_OPERATOR=1` also applies the
per-node 5-by-5 mobility blocks in parallel inside GMRES, using
`REFERENCE_PARALLEL_WORKERS`. This is off by default because the GMRES operator is
called frequently and small grids can lose time to thread scheduling overhead.
The per-step CSV includes both `parallel_workers` for M4tensor assembly and
`operator_workers` for this matrix-vector path.

## Time accuracy check

`qtensor_time_accuracy` runs a self-convergence check for the second-order time
stepper on a fixed spatial grid.  It solves to the same final time with
`Nt, 2*Nt, 4*Nt, ...`, compares adjacent final states, and writes
`time_accuracy_results.csv`.

This is a separate CMake project under `projects/time_accuracy/`:

```sh
cmake -S projects/time_accuracy -B build-time-accuracy
cmake --build build-time-accuracy --target qtensor_time_accuracy

TIME_ACCURACY_N=4 \
TIME_ACCURACY_FINAL_TIME=0.02 \
TIME_ACCURACY_BASE_NT=2 \
TIME_ACCURACY_LEVELS=3 \
./build-time-accuracy/qtensor_time_accuracy
```

Useful variables:

- `TIME_ACCURACY_N`: spatial polynomial degree, default `5`.
- `TIME_ACCURACY_FINAL_TIME`: final time, default `0.04`.
- `TIME_ACCURACY_BASE_NT`: coarsest time-step count, default `4`.
- `TIME_ACCURACY_LEVELS`: number of refinements, default `4`.
- `TIME_ACCURACY_MIN_L2_ORDER`: failure threshold for the finest observed L2
  order, default `1.75`.
- `TIME_ACCURACY_OUTPUT_DIR`: output directory, default `cpp_eigen/time_accuracy`.

## Smooth efficiency example

`qtensor_efficiency_smooth` runs the second-order solver on a smooth continuous
Dirichlet profile with matching initial data:

- `s0(x,y) = 0.60 + 0.005*sin(x+y)`.
- Fixed x-direction director, so the boundary has no side jumps or corner
  discontinuities.
- Default model parameters are `c02 = 20`, `c21 = 1.6e-1`, `c22 = 2.0e-1`,
  and `c24 = 0`.

The target always disables M4tensor/operator parallelism so the reported timing
focuses on serial solver work.  It also disables per-step `.mat` history by
default, though that output choice can still be overridden with
`REFERENCE_SAVE_QN_HISTORY`.

```sh
cmake -S projects/efficiency_smooth -B build-efficiency-smooth
cmake --build build-efficiency-smooth --target qtensor_efficiency_smooth

./build-efficiency-smooth/qtensor_efficiency_smooth
```

Results are written under `cpp_eigen/output_efficiency_smooth/` by default.
The main file is `efficiency_step_stats.csv`, with one row per time step and
these columns:

- `m4tensor_calls`: number of local M4tensor evaluations.
- `m4tensor_bfgs_iter_total`: sum of BFGS iterations over all grid nodes.
- `m4tensor_line_search_steps_total`: accumulated LineSearch internal steps.
- `nnewton`: Newton iterations for the nonlinear system.
- `gmres_total_iter`: total GMRES iterations over all Newton iterations.
- `newton_solve_seconds`: time-step wall time minus mobility assembly time.

Useful variables:

- `EFFICIENCY_N`: spatial polynomial degree, default `31`.
- `EFFICIENCY_FINAL_TIME`: final time, default `1`.
- `EFFICIENCY_NT`: time-step count, default `10`.
- `EFFICIENCY_DT`: optional requested time step; when set, `Nt` is rounded from
  `T/dt`.
- `EFFICIENCY_C02`, `EFFICIENCY_C21`, `EFFICIENCY_C22`: model parameters,
  default `20`, `1.6e-1`, and `2.0e-1`.
- `EFFICIENCY_OUTPUT_DIR`: output directory, default
  `cpp_eigen/output_efficiency_smooth`.

## Defect initial-condition runs

This package contains three defect-seeded initial conditions that can be run as
standalone CMake targets or by double-clickable command files on macOS.

### One-click / IDE targets

After opening this folder as a CMake project, select and run one of these targets:

- `qtensor_defect_wors_diagonal`  
  Square tangent/parallel anchoring with a WORS/order-reconstruction seed.  The
  initial condition places low-order cores on the two diagonals `x = y` and
  `x = -y`.

- `qtensor_defect_radial_hedgehog`  
  Radial Dirichlet anchoring with a single degree `+1` radial hedgehog seed.  The
  center has an isotropic core.

- `qtensor_defect_double_half`  
  Radial Dirichlet anchoring with two degree `+1/2` defect seeds initially placed
  at `(-d, 0)` and `(d, 0)`.

- `qtensor_defect_wors_diagonal_vertical`  
  In-plane boundary-normal Dirichlet anchoring with the WORS/order-reconstruction
  diagonal seed.  The director is perpendicular to the boundary direction:
  y-like on the top/bottom edges and x-like on the left/right edges.

- `qtensor_defect_wors_diagonal_vertical_matched`  
  In-plane boundary-normal Dirichlet anchoring with a WORS diagonal seed whose
  interior director also matches the vertical boundary preference: y-like near
  the top/bottom edges and x-like near the left/right edges.

The target-specific output directories are:

- `cpp_eigen/output_defect_wors_diagonal/`
- `cpp_eigen/output_defect_radial_hedgehog/`
- `cpp_eigen/output_defect_double_half/`
- `cpp_eigen/output_defect_wors_diagonal_vertical/`
- `cpp_eigen/output_defect_wors_diagonal_vertical_matched/`

Each output directory contains at least `q0.csv`, `q_reference.csv`, `energy.csv`,
`boundary_error.csv`, and `step_stats.csv`.  If `REFERENCE_SAVE_QN_HISTORY=1`, the
per-step `.mat` files are written under that target's `qn_steps/` directory.
For `qtensor_defect_double_half`, `qtensor_defect_wors_diagonal_vertical`, and
`qtensor_defect_wors_diagonal_vertical_matched`, per-step eigenvalues of each
local 5-by-5 mobility block `M` are also saved by default under
`m_eigenvalues/`.  Each file has one row per grid node and columns `lambda1`
through `lambda5`, sorted ascending.  Set `REFERENCE_SAVE_M_EIGENVALUES=0` to
disable this output, or set `REFERENCE_SAVE_M_EIGENVALUES=1` on other targets to
enable the same history.  `REFERENCE_M_EIGENVALUE_DIR` overrides the output
directory.

### Double-click scripts

On macOS, double-click:

- `run_defect_wors_diagonal.command`
- `run_defect_radial_hedgehog.command`
- `run_defect_double_half.command`
- `run_all_three_defects.command`

On Linux, run the corresponding shell scripts:

```sh
./run_defect_wors_diagonal.sh
./run_defect_radial_hedgehog.sh
./run_defect_double_half.sh
./run_all_three_defects.sh
```

### Environment variables for the seeds

All defect targets can still be adjusted without recompiling:

```sh
REFERENCE_INITIAL_S0=0.60 \
REFERENCE_INITIAL_CORE_RADIUS=0.12 \
REFERENCE_INITIAL_TRANSITION_WIDTH=0.05 \
REFERENCE_INITIAL_HALF_DEFECT_DISTANCE=0.35 \
./build/qtensor_defect_double_half
```

Useful variables:

- `REFERENCE_INITIAL_CONDITION`: `harmonic_extension`, `wors_diagonal_defect`,
  `wors_diagonal_vertical_defect`, `radial_hedgehog_defect`, or
  `double_half_defect`.
- `REFERENCE_ANCHORING`: `parallel`, `normal`, `tangent_ccw45`,
  `radial_defect`, or `vertical`.
- `REFERENCE_INITIAL_S0`: scalar order parameter used by the analytic seed.
- `REFERENCE_INITIAL_CORE_RADIUS`: core size `rho` in the tanh low-order factor.
- `REFERENCE_INITIAL_TRANSITION_WIDTH`: WORS transition width `delta`.
- `REFERENCE_INITIAL_HALF_DEFECT_DISTANCE`: half-distance `d` between the two
  `+1/2` defect centers.
- `REFERENCE_INITIAL_PHASE_SHIFT`: optional phase offset for the two-`+1/2` seed.
