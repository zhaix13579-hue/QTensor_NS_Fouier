# Self-Convergence Interpretation Notes

Ntime-doubling self-convergence removes dependence on a single finest-step
reference solution.  It does not remove all possible contamination.

Interpretation rules:

- If q/v/combined_qv adjacent-difference orders approach 2 and the differences
  are monotone and above roundoff, the smoke trend is promising.
- If v remains below 2 while q is better behaved, inspect solver tolerance,
  pressure/projection diagnostics, and spatial contamination.
- If adjacent differences are nonmonotone or near roundoff, the run is not
  informative and orders are reported as `NaN` for the affected pair.
- Pressure and pressure-gradient orders are auxiliary diagnostics only.

Allowed report conclusions:

```text
qv_appears_second_order_in_self_convergence
velocity_below_second_order_in_self_convergence
space_error_contamination_suspected
solver_tolerance_contamination_suspected
non_informative_roundoff_or_nonmonotone
unresolved
```

None of these conclusions is a production-grade validation claim.
