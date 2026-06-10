# BE2 Periodic Core

This branch contains a trimmed MATLAB core for the periodic second-order
Beris-Edwards workflow.  The full project history, reports, benchmark
artifacts, Dirichlet/LGL code, C++ FFT port, and large regression suite are
kept out of this branch.

The core solver entry point is:

```matlab
BE2_run_periodic_case(opts)
```

It keeps the periodic full-parameter startup, second-order BE2 stepping,
Newton/GMRES solve path, pressure projection, analytic matrix-free JVP,
admissibility checks, closure solve, and the Round 52/53 pointwise closure
block/tensor apply helpers needed by the current periodic BE2 implementation.

Pressure is diagnostic-only.  This branch does not claim pressure
second-order accuracy or full production validation.

## Layout

```text
README.md
startup_be2.m
src/
  admissibility/
  chemistry/
  closure/
  config/
  diagnostics/
  jvp/
  legacy_closure/
  ops/
  projection/
  quadrature/
  residual/
  solver/
  startup/
  state/
examples/run_BE2_periodic_core_case.m
tests/test_BE2_periodic_core_case.m
```

`src/legacy_closure/` contains the legacy MATLAB closure routines required by
the periodic core path.  They were moved into the package so this branch does
not depend on the removed top-level `matlab/` folder.

## Quick Start

Run from this folder:

```matlab
startup_be2
test_BE2_periodic_core_case
[result, run_info, opts] = run_BE2_periodic_core_case();
```

The example defaults to a small smooth periodic case:

```text
Nx = 4
Ny = 4
dt = 1.0e-3
num_steps = 3
initial_case = case_03_mixed_qv_smooth
startup_policy = full_parameter_first_order_startup
closure_mode = production
save_lightweight = true
output_dir = output/core_cases
use_step_local_closure_cache = true
use_step_local_derivative_cache = true
use_round53_pointwise_closure_blocks = true
use_closure_parfor = false
```

Generated local outputs under `output/` are ignored by git.

## Non-Goals

This trimmed branch intentionally excludes:

- historical round reports and generated validation artifacts;
- FFT/C++ and Dirichlet/LGL projects;
- broad manufactured-solution and convergence experiment suites;
- prototype Newton/GMRES preconditioner experiments;
- generated large-grid benchmark and profiling artifacts.

Do not use this branch to claim a fully production-validated solver, pressure
second-order accuracy, or validation across all parameter regimes.
