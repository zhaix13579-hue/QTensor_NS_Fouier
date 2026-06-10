# Round 46 JVP/GMRES Allocation Audit

Pressure is diagnostic-only.

- `grid_size`: [16 16]
- `num_matvec_calls`: 39
- `mean_jvp_apply_time`: 0.2542733141025642
- `max_jvp_apply_time`: 0.3178764166666667
- `estimated_temp_array_count`: 156
- `pack_unpack_count`: 78
- `repeated_operator_build_count`: 0
- `repeated_fft_wavenumber_build_count`: 0
- `repeated_closure_block_build_count`: 20992
- `forbidden_candidates_detected`: 0
- `pressure_diagnostic_only`: 1
- `production_validated`: 0

## Safe Candidates

- cache FFT wave-number arrays
- cache constant spectral multipliers
- preallocate shape-only packing buffers
- instrument GMRES operator call allocation

## Notes

- allocation audit is counter-based
- fine internal JVP split remains partial
- closure blocks are qbar-dependent and not globally cache-safe
