# BE2 Periodic MATLAB Solver

This folder is an independent MATLAB implementation of the periodic
second-order Beris-Edwards workflow.  The current state is a
production-candidate periodic solver interface, not a fully
production-validated solver.

The active entry point is:

```matlab
BE2_run_periodic_case(opts)
```

It includes smooth periodic initial states, full-parameter first-order
startup, second-order BE2 stepping, Newton/GMRES solves, pressure projection,
matrix-free analytic JVPs, MATLAB BFGS + Wolfe closure, lightweight output,
and optional performance paths.

Pressure is diagnostic-only.  It is not included in the primary q/v combined
norm, and second-order pressure accuracy is not claimed.

## Quick Start

Run from this folder:

```matlab
startup_be2
test_BE2_run_periodic_research_case
[result, run_info, research] = run_BE2_periodic_research_case();
disp(research)
```

The research-case runner writes a compact MAT file, Markdown summary, and CSV
summary under:

```text
reports/research_cases/
```

For the full regression suite:

```matlab
startup_be2
run_all_tests_be2
```

## Recommended First Research Run

Use the provided example before changing parameters:

```matlab
[result, run_info, research] = run_BE2_periodic_research_case();
```

Default configuration:

```text
Nx = 16
Ny = 16
dt = 5.0e-4
num_steps = 6
initial_case = case_03_mixed_qv_smooth
startup_policy = full_parameter_first_order_startup
closure_mode = production
save_lightweight = true
output_stride = 1
record_closure_diagnostics = true
save_heavy_closure_blocks = false
production_validated = false
pressure_diagnostic_only = true
```

The default example enables these opt-in implementation flags for this
specific run:

```text
use_step_local_closure_cache = true
use_step_local_derivative_cache = true
use_round53_pointwise_closure_blocks = true
```

These flags are intended to preserve formulas while using already-tested
storage/apply paths.  Keep the generated summary with the run, because it
records the exact flags.

## Initial Cases

Available `initial_case` values are defined in
`src/solver/BE2_make_periodic_initial_state.m`:

```text
case_01_near_isotropic_smooth
case_02_velocity_vortex_smooth
case_03_mixed_qv_smooth
stress_01_moderate_q_amplitude
stress_02_near_boundary_but_admissible_q
stress_03_velocity_vortex_stronger
invalid_q_for_failure
```

Use `case_03_mixed_qv_smooth` for the first practical run.  Use the stress
cases only when the goal is robustness testing rather than baseline behavior.
`invalid_q_for_failure` is a negative test case.

## Useful Flags

Safe or commonly useful flags:

```text
use_step_local_closure_cache
use_step_local_derivative_cache
use_round53_pointwise_closure_blocks
record_closure_diagnostics
save_lightweight
save_restart_history
output_stride
use_constant_spectral_cache
use_shape_only_buffers
use_batch_export
diagnostic_sampling_stride
```

Profiling flags:

```text
profile_runtime
profile_fine_grained
profile_jvp
profile_gmres
profile_residual
profile_closure
profile_projection
profile_export
profile_jvp_substages
profile_jvp_component_terms
```

Closure parallelism is opt-in:

```text
use_closure_parfor = true
closure_parallel_backend = "parfor"
closure_parfor_num_workers = 2
closure_parfor_start_pool_if_missing = true
```

Only use this when a MATLAB parallel pool is available and pool startup time is
accounted for separately.  It should not be treated as the default small-grid
path.

## Flags Not Recommended For Research Claims

The preconditioner family is still prototype/smoke-test material.  Do not use
these flags to make solver-performance or production claims:

```text
use_P0_preconditioner
use_round51_preconditioner_smoke
use_round52_preconditioner
use_round52_preconditioner_smoke
round52_preconditioner_candidate
```

Debug, failure-injection, strict audit, and test-only flags should stay out of
research runs unless the purpose is explicitly to test those paths.

Do not replace the exact analytic JVP with finite-difference or
residual-differencing matvecs.  The solver options record:

```text
uses_finite_difference_jvp = false
uses_residual_differencing_matvec = false
```

## Current Non-Claims

Do not claim any of the following from this project state:

```text
fully production-validated solver
Dirichlet/LGL second-order solver completion
pressure second-order accuracy
validation across all parameter regimes
large-grid long-time validation
benchmark-stable speedup from Round 53 pointwise closure blocks
production-ready Newton/GMRES preconditioner
```

Round 53 established the correct pointwise closure block/tensor apply structure
for `M`, `M_inv`, `m4P`, and `Q4`.  The latest small deterministic timing did
not claim a speedup; it only verified structural equivalence.

## Key Files

```text
src/solver/BE2_make_periodic_solver_options.m
src/solver/BE2_run_periodic_case.m
src/solver/BE2_make_periodic_initial_state.m
src/solver/BE2_save_periodic_run_lightweight.m
examples/run_BE2_periodic_research_case.m
tests/test_BE2_run_periodic_research_case.m
reports/codex_report_round_53.md
reports/round53/periodic_BE2_project_acceptance_review.md
```

## Output Policy

Lightweight output stores saved q/v/p states, step diagnostics, a solver
summary, public options, and a small parameter summary.  Heavy closure blocks,
JVP matrices, and Krylov vectors are not saved by default.

The research runner additionally writes a one-row CSV and a Markdown summary
with the practical run configuration, diagnostic thresholds, key norms, and the
explicit non-claim fields `production_validated=false` and
`pressure_diagnostic_only=true`.
