# Velocity-Focused Convergence Criteria

Protocol V2 uses q and velocity as primary convergence metrics:

```matlab
err.q_l2
err.v_l2
err.combined_qv_l2
```

where:

```matlab
combined_qv_l2 = sqrt(q_l2^2 + v_l2^2)
```

Pressure diagnostics are reported separately:

```matlab
err.p_zero_mean_l2
err.gradp_l2
err.combined_with_pressure_l2
```

Primary conclusions should be based on:

- q error trend;
- velocity error trend;
- `combined_qv_l2` trend;
- q admissibility;
- post-projection divergence.

Pressure order can be lower without automatically failing a velocity-focused
smoke experiment. If velocity order is below two, the report must say so
directly and avoid production-grade accuracy claims.
