# Round 45 Safe Optimization Recommendations

These recommendations preserve mathematical semantics.

Pressure remains diagnostic-only.

- instrument GMRES operator call allocation
- preallocate temporary arrays in JVP apply
- cache FFT wave-number arrays
- cache constant spectral operators
- reduce diagnostics sampling frequency
- batch export after run
- avoid heavy closure block saving
- profile closure warm-start behavior
- audit vectorization of closure block assembly

- `forbidden_recommendations_detected`: 0
