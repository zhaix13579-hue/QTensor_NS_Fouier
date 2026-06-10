# Regression data

This directory is reserved for small deterministic MATLAB dump files used by the C++ regression tests.

Recommended conventions:

- Keep generated data small enough for quick local checks, usually `n=4`, `n=6`, or `n=8`.
- Use fixed MATLAB random seeds such as `rng(1)`.
- Prefer plain text while the project has no MAT/HDF5 dependency.
- Do not store production trajectories here; use explicit output paths instead.
