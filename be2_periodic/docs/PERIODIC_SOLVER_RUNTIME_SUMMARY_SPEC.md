# Periodic Solver Runtime Summary Spec

Status: Round 39 runtime and iteration diagnostics for the production-candidate periodic BE2 workflow. This is not a fully production-validated solver.

## Purpose

Runtime summaries support later optimization and triage. They are diagnostic only and do not alter the solver algorithm.

## Supported Inputs

`BE2_periodic_runtime_profile_summary` accepts:

```text
a run result with history
a bounded suite with cases
```

## Required Fields

```text
total_runtime
runtime_per_step
max_runtime_step
mean_newton_iterations
max_newton_iterations
mean_gmres_iterations
max_gmres_iterations
mean_closure_iter
max_closure_iter
max_closure_grad_norm
closure_failure_count
newton_failure_count
pressure_diagnostic_only
```

The fields summarize existing diagnostics only. No residual, JVP, startup, closure, or projection formula is changed.
