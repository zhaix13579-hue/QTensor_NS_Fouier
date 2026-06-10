# Batch Export And Diagnostic Sampling Policy

Round 47 adds:

```text
BE2_batch_export_periodic_history
BE2_diagnostic_sampling_policy
```

## Policy

- Batch export writes compact run output after the run.
- Full history remains available for safety summaries.
- Sampled diagnostics are for saved output only.
- Failure detection still uses every step.
- Safety checks are not skipped.
- Heavy closure blocks are not exported.

Pressure remains diagnostic-only.
