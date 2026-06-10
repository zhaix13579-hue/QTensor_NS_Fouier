# Forced Full BE2 Solver Limitations

The Round 30 full continuous-forced solve is limited by design:

- It is experiment-only and smoke-scale.
- It uses small periodic grids only.
- It uses short time windows only.
- It uses exact manufactured history to isolate discretization error.
- It uses the existing second-order residual and analytic JVP without formula
  edits.
- It does not create a production stepper, production trajectory runner, or
  production Newton-GMRES solver.

The initial Newton guess is exact manufactured unknown plus a small
deterministic perturbation by default.  This avoids an uninformative early exit
from starting exactly at a state whose residual is already at local truncation
scale.

Pressure is not a primary q/v convergence criterion.  Zero-mean pressure and
pressure-gradient errors remain auxiliary diagnostics.
