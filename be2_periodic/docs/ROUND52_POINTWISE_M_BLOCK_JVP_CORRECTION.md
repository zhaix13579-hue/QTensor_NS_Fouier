# Round 52 Pointwise M-Block JVP Correction

Round 52 corrects the Round 51 interpretation of `M*DIplus(dq)`.

The admissible split is:

```text
w = DIplus(dq)
y_i = M_i * w_i
```

`DIplus(dq)` may be produced by analytic spectral differentiation. That does
not prevent the left multiplication by `M` from being pointwise once `w` is
available on the physical grid.

The production default is unchanged. The Round 52 pointwise `M` apply path is
guarded by `use_round52_pointwise_M_DIplus_jvp = false` by default.

No residual formula, analytic JVP formula, startup formula, closure BFGS/Wolfe
line search, tolerance, pressure projection, or q admissibility policy is
changed.
