# Round 46 Performance Preparation Summary Spec

Round 46 summarizes JVP/GMRES performance preparation without changing formulas.

Required reports:

- `reports/round46/jvp_gmres_allocation_audit.md`
- `reports/round46/jvp_substage_timing.csv`
- `reports/round46/spectral_operator_reuse_audit.md`
- `reports/round46/cache_on_off_equivalence.md`
- `reports/round46/performance_preparation_summary.md`
- `reports/periodic_solver_round46_summary.md`

## Candidate Classes

A. Can implement next round:

- cache FFT wave-number arrays
- cache constant spectral multipliers
- batch export after run
- reduce diagnostic sampling frequency
- preallocate shape-only packing buffers

B. Needs more audit:

- closure warm-start strategy
- vectorization of closure block assembly
- JVP apply temporary-buffer reuse
- GMRES operator allocation reuse

C. Forbidden:

- change BFGS solver
- change Wolfe LineSearch
- loosen closure/Newton/GMRES tolerance
- finite-difference JVP
- skip pressure projection
- skip q admissibility
- alter residual/JVP formulas
- cache q-dependent closure blocks incorrectly

The solver status remains performance-audited production-candidate, not fully production-validated.
