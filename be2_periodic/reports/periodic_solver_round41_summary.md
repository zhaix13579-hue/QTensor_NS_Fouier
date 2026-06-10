# Periodic Solver Round 41 Summary

The periodic BE2 solver remains a bounded, restart-chain-tested, stress-matrix-tested, diagnostics-exportable production-candidate workflow. It is not a fully production-validated solver.

Pressure is diagnostic-only.

## Capped Long Run

- `success`: 1
- `reason`: completed
- `conclusion`: bounded_long_run_passed
- `num_steps_completed`: 12
- `runtime_total`: 16.03113820833333
- `max_div_after_projection`: 3.800380353740062e-07
- `min_q_margin`: 0.3076700830154168
- `max_closure_iter`: 8
- `max_closure_grad_norm`: 8.971945933589268e-07
- `closure_failure_count`: 0
- `newton_failure_count`: 0

## Manual N32 Status

- `status`: not_run_manual_only
- `success`: 0
- `reason`: not_run_manual_only
- `num_steps_completed`: 0
- `runtime_total`: 0

## Stress Matrix

- `conclusion`: bounded_stress_matrix_passed
- `max_div_after_projection`: 7.25737825230621e-07
- `min_q_margin`: 0.09639730366722291
- `max_closure_iter`: 12
- `max_closure_grad_norm`: 8.389195913223367e-07
- `closure_reset_count`: 307
- `closure_line_search_failure_count`: 0
- `closure_failure_count`: 0
- `newton_failure_count`: 0
- `runtime_total`: 7.901225583333333

## Exports

- `long_run_summary_csv_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/long_run/long_run_summary.csv
- `long_run_summary_md_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/long_run/long_run_summary.md
- `long_run_diagnostics_csv_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/long_run/long_run_diagnostics.csv
- `stress_matrix_summary_csv_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/long_run/stress_matrix_summary.csv
- `stress_matrix_summary_md_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/long_run/stress_matrix_summary.md

## Limitations

- Long-time validation remains capped and bounded.
- True large-grid validation remains outside this round.
- Broad parameter validation remains outside this round.
- Dirichlet/LGL validation remains outside this round.
