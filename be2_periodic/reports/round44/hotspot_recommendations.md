# Round 44 Hotspot Recommendations

These recommendations preserve mathematical semantics.

Pressure is diagnostic-only.

- profile analytic JVP apply and GMRES matvec allocation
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
- add fine-grained passive timing around closure/JVP

- `forbidden_recommendations_detected`: 0
- `next_round_candidate`: profile analytic JVP apply and GMRES matvec allocation
