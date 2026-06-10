# Full BE2 Exact-State Audit Policy

Round 27 is an audit, not a solver.

Policy:

- Do not solve the forced full BE2 system.
- Do not modify production residual or analytic JVP formulas.
- Do not create production steppers, solvers, or runners.
- Use small periodic grids only.
- Keep the manufactured Q field in the physical interior.
- Require qbar projection count to be zero for the smooth interior audit.
- Report poor scaling honestly instead of hiding it with discrete residual
  forcing.

