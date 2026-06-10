# Round 46 Performance Preparation Summary

The periodic BE2 solver is a medium-grid-bounded, resumable, passively-profiled, performance-audited production-candidate workflow.

It is not fully production-validated.

Pressure is diagnostic-only.

- `success`: 1
- `reason`: completed
- `conclusion`: jvp_gmres_audit_case_completed
- `Nx`: 16
- `Ny`: 16
- `num_steps_completed`: 4
- `runtime_total`: 21.83740045833333
- `runtime_per_step`: 5.459350114583334
- `forbidden_candidates_detected`: 0
- `pressure_diagnostic_only`: 1
- `production_validated`: 0

## JVP Substage Timing

- `unpack_time`: 0.002220041666666667
- `core_apply_time`: 9.916659250000002
- `pack_time`: 0.0004334583333333333
- `total_time`: 9.921579500000002
- `call_count`: 39
- `fine_internal_split_partial`: 1

`fine internal JVP split remains partial`.

## Candidate Classification

### A. Can Implement Next Round

- cache FFT wave-number arrays
- cache constant spectral multipliers
- batch export after run
- reduce diagnostic sampling frequency
- preallocate shape-only packing buffers

### B. Needs More Audit

- closure warm-start strategy
- vectorization of closure block assembly
- JVP apply temporary-buffer reuse
- GMRES operator allocation reuse

### C. Forbidden

- change BFGS solver
- change Wolfe LineSearch
- loosen closure/Newton/GMRES tolerance
- finite-difference JVP
- skip pressure projection
- skip q admissibility
- alter residual/JVP formulas
- cache q-dependent closure blocks incorrectly
