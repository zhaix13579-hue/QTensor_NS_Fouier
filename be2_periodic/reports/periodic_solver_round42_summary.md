# Periodic Solver Round 42 Summary

The periodic BE2 solver remains a production-candidate workflow. It is not a fully production-validated solver.

Pressure is diagnostic-only.

## N32 Archive Case

- `status`: completed
- `success`: 1
- `reason`: completed
- `conclusion`: n32_bounded_smoke_completed
- `num_steps_completed`: 4
- `runtime_total`: 64.87549016666667
- `max_div_after_projection`: 2.631869009132408e-10
- `min_q_margin`: 0.3085149523233015

## Extended Bounded Long Run

- `success`: 1
- `reason`: completed
- `conclusion`: extended_bounded_long_run_passed
- `num_steps_completed`: 32
- `runtime_total`: 46.08447541666666
- `max_div_after_projection`: 3.800380353740062e-07
- `min_q_margin`: 0.3051008366830907

## Multi-Round Status

- `source_file_count`: 26
- `success_count`: 35
- `failure_count`: 0
- `runtime_cap_count`: 0
- `n32_status`: completed
- `long_run_status`: passed
- `stress_matrix_status`: passed

## Evidence Archive

- `markdown_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/periodic_solver_production_candidate_evidence_round42.md
- `mat_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/periodic_solver_production_candidate_evidence_round42.mat
- `production_validated`: 0
- `pressure_diagnostic_only`: 1

## Exports

- `n32_summary_csv_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/round42/n32_summary.csv
- `extended_longrun_summary_csv_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/round42/extended_longrun_summary.csv
- `combined_round42_summary_csv_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/round42/combined_round42_summary.csv
- `combined_round42_summary_md_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/round42/combined_round42_summary.md

## Limitations

- True long-time validation remains outside this round.
- True large-grid validation remains outside this round.
- Broad parameter validation remains outside this round.
- Dirichlet/LGL validation remains outside this round.
