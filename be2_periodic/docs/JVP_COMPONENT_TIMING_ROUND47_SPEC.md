# JVP Component Timing Round 47 Spec

Round 47 adds `BE2_profile_jvp_component_terms_round47`.

## Recorded Fields

- `unpack_time`
- `constant_operator_access_time`
- `q_component_apply_time`
- `velocity_component_apply_time`
- `fft_derivative_time`
- `closure_dependent_term_time`
- `pack_time`
- `total_time`
- `call_count`
- `split_completeness`

## Split Completeness

Allowed values:

```text
coarse
partial
component_level
unresolved
```

The Round 47 implementation reports `partial` because it does not copy or rewrite the analytic JVP formula.
