# Full BE2 L2 Manufactured Verification Cases

Round 34 defines three smooth periodic manufactured cases through
`BE2_l2_verification_case_family`.

```text
case_01_small_amplitude_q_dominated
case_02_velocity_dominated
case_03_mixed_qv_coupled
```

Each case records:

```matlab
case.name
case.q_amplitude
case.v_amplitude
case.pressure_amplitude
case.omega
case.description
```

The case-family helper also checks the diagnostics needed for the L2 protocol:

- `q` is admissible;
- `qbar_projection_count = 0`;
- `q` is away from the lower physical boundary;
- `v` is divergence-free to spectral roundoff;
- `p` is zero-mean;
- forcing values are finite.

These are manufactured verification cases, not production problem presets.
