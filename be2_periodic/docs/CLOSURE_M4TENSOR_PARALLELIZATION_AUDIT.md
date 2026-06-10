# Closure M4tensor Parallelization Audit

The closure path is audited as a per-grid-point computation:

- `BE2_closure_from_qbar_periodic`
- `BE2_closure_solve_from_q`
- `BE2_closure_single_Qmat`
- `M4tensor_Q`
- BFGS plus Wolfe line search
- `quasi_entropy4`

The audit checks whether each point depends only on its local projected Q
matrix and whether post-loop reductions are limited to diagnostics.  Parallel
execution is not enabled by default.
