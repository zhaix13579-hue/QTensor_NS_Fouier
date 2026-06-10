# Pressure Error Diagnostics Spec

Projection methods can produce pressure diagnostics that are less accurate than
velocity diagnostics, especially for pressure-correction formulations. Protocol
V2 therefore separates pressure from the primary convergence norm.

`BE2_pressure_error_diagnostics(p_num, p_ref, ops, params, opts)` reports:

```matlab
perr.raw_l2
perr.zero_mean_l2
perr.gradient_l2
perr.raw_linf
perr.zero_mean_linf
perr.gradient_linf
perr.mean_num
perr.mean_ref
perr.gauge_shift
```

Rules:

- raw pressure error is reported for context;
- zero-mean pressure error removes gauge offsets;
- grad-pressure error is reported separately;
- pressure does not enter `combined_qv_l2`;
- large pressure errors produce diagnostic warnings, not automatic q/v failure.
