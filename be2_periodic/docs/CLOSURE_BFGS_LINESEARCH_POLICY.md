# Closure BFGS LineSearch Policy

Round 36 locks the BE2 periodic closure minimization path to the MATLAB
quasi-entropy closure method used by the user reference projects.

Production closure path:

```text
BE2_closure_from_qbar_periodic
  -> BE2_closure_single_Qmat
  -> M4tensor_Q
  -> bfgs
  -> LineSearch
  -> quasi_entropy4
```

Round 36 also provides `BE2_closure_solve_from_q`,
`BE2_closure_bfgs_linesearch_solver`, and `BE2_closure_line_search_wolfe` as a
diagnostic/audit wrapper that exposes BFGS and line-search information.  The
production block output remains bit-compatible with the MATLAB `M4tensor_Q`
path to avoid changing existing residual/JVP regression fixtures.

The solver uses inverse-Hessian BFGS with the MATLAB default settings:

```text
initial inverse Hessian = eye(3)
max_iteration = 100
TOL = 1e-6
Wolfe rho = 0.05
Wolfe sigma = 0.9
initial upper alpha = 2
reset inverse Hessian when norm(y) < 1e-10 or y' s <= 1e-10
```

The line search keeps the reference Wolfe conditions, admissible-domain
`mark(alpha)`, three-point cubic interpolation, and two-point cubic
interpolation.  Protective checks only reject non-finite, non-positive, or
inadmissible candidates.  The reference MATLAB `LineSearch.m` returns the
current admissible candidate if its internal loop reaches 100 iterations; the
BE2 wrapper preserves that behavior and records it in diagnostics.

This path is not Newton, trust-region, fixed-step, Armijo-only, or empirical
closure.
