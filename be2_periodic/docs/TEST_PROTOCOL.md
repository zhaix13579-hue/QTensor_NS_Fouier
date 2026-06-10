# Test Protocol

Run:

```matlab
startup_be2
run_all_tests_be2
```

Every `tests/test_BE2_*.m` file must hard-fail with `error(...)` on failed
checks. Printing alone is not sufficient.

Round 01 required checks:

- Q mapping round trip, symmetry, and trace-free conditions.
- Right Gauss-Radau endpoint, weights, positivity, and polynomial exactness.
- Fourier derivative accuracy for resolved trigonometric modes.
- Poisson sign recovery for `Delta phi = rhs`.
- CN pressure projection divergence reduction and unchanged `v3`.
- Q_epsilon seven-region projection coverage and idempotence.

