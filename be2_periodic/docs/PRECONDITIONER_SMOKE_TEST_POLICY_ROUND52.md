# Round 52 Preconditioner Smoke Test Policy

The smoke matrix compares each candidate with unpreconditioned GMRES on a small
deterministic case.

Recorded fields include:

- candidate name
- status
- GMRES iterations
- linear residual
- nonlinear residual after correction
- runtime
- setup time
- apply time
- reason
- recommendation

Classification policy:

- fewer iterations and acceptable residual: promising
- fewer iterations but higher runtime: mathematically promising, costly
- degraded residual: reject current form
- more iterations: reject or redesign
- design-only candidate: record metadata, do not apply

No smoke result is a production-scale validation.
