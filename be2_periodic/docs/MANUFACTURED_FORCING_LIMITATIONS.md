# Manufactured Forcing Limitations

Round 26 is a first continuous-forcing smoke experiment.

Limitations:

- The default model is `velocity_pressure_only`, not the full BE2 coupled
  closure model.
- Closure, mobility, M4, Iplus, and chemistry terms are not continuously forced
  in this first model.
- Results are small-grid and short-time diagnostics only.
- Passing this experiment is not a production-grade second-order validation.
- Pressure is reported separately because projection pressure can have different
  accuracy behavior from velocity.

The intended next step is a full BE2 continuous manufactured forcing model with
experiment-only wrappers for the closure and Q/momentum source terms.

