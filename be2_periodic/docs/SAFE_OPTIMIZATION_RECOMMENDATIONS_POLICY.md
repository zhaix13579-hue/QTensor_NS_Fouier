# Safe Optimization Recommendations Policy

Round 44 may recommend only performance work that preserves numerical semantics.

Allowed recommendation classes:

- cache repeated FFT wave-number arrays
- cache constant spectral operators
- reduce diagnostic sampling frequency
- turn off verbose per-step logging by default
- profile closure pointwise calls
- audit closure warm-start strategy
- audit vectorization opportunities in closure block assembly
- avoid saving heavy blocks
- batch CSV/Markdown export after run
- reuse allocation buffers where safe

Forbidden recommendations:

- replace BFGS with Newton
- replace Wolfe line search with Armijo-only
- loosen closure tolerance for speed
- use finite-difference JVP
- drop q admissibility checks
- skip pressure projection
- alter residual/JVP formulas

The solver remains `production_candidate_periodic_solver`, with `production_validated = false` and pressure diagnostic-only.
