# JVP Substage Timing Spec

Round 46 adds passive coarse substage timing around the analytic JVP operator.

## Current Split

The first version records:

- `unpack_time`
- `core_apply_time`
- `pack_time`
- `total_time`
- `call_count`

The detailed mathematical internals are intentionally not copied or rewritten in the profiler. Therefore:

```text
fine internal JVP split remains partial
```

## Reserved Fine Stages

The report keeps placeholders for:

- `q_part_time`
- `velocity_part_time`
- `gradient_fft_time`
- `divergence_fft_time`
- `closure_term_time`
- `chemical_potential_term_time`
- `mobility_term_time`
- `stress_term_time`

Those values remain unresolved until a future round can instrument existing lower-level routines without formula duplication.

## Equivalence Rule

Profiled and unprofiled JVP outputs must match exactly for the deterministic test direction. The profiler may add diagnostic overhead only when `profile_jvp_substages = true`.
