# Periodic Solver Round 43 Summary

The periodic BE2 solver remains a production-candidate workflow. It is not a fully production-validated solver.

Pressure is diagnostic-only.

## N16 Bounded Long Run

- `status`: completed
- `success`: 1
- `reason`: completed
- `conclusion`: n16_bounded_long_run_passed
- `num_steps_completed`: 32
- `runtime_total`: 175.0714954166667
- `runtime_per_step`: 5.470984231770833
- `max_div_after_projection`: 1.113374472662418e-10
- `min_q_margin`: 0.3050145434124683

## N32 Capped Extended Smoke

- `status`: completed
- `success`: 1
- `reason`: completed
- `conclusion`: n32_capped_extended_completed
- `num_steps_completed`: 8
- `runtime_total`: 149.5719940833333
- `runtime_per_step`: 18.69649926041667
- `max_div_after_projection`: 3.589812015135285e-10
- `min_q_margin`: 0.3080340212116595

## Cross-Grid Trend

- `conclusion`: cross_grid_diagnostics_stable_in_bounded_runs
- `grid_levels`: [8 16 32 32]
- `runtime_per_step`: [1.4401399 5.4709842 16.218873 18.696499]
- `max_div_after_projection`: [3.8003804e-07 1.1133745e-10 2.631869e-10 3.589812e-10]
- `min_q_margin`: [0.30510084 0.30501454 0.30851495 0.30803402]
- `max_closure_iter`: [9 9 8 8]
- `max_gmres_iterations`: [9 11 16 16]

## Evidence Update

- `markdown_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/periodic_solver_round43_evidence_update.md
- `mat_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/periodic_solver_round43_evidence_update.mat
- `n16_bounded_long_run_status`: completed
- `n32_capped_extended_status`: completed
- `cross_grid_trend_status`: cross_grid_diagnostics_stable_in_bounded_runs
- `production_validated`: 0
- `pressure_diagnostic_only`: 1

## Exports

- `n16_bounded_long_summary_csv_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/round43/n16_bounded_long_summary.csv
- `n32_capped_extended_summary_csv_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/round43/n32_capped_extended_summary.csv
- `cross_grid_diagnostics_summary_csv_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/round43/cross_grid_diagnostics_summary.csv
- `combined_round43_summary_csv_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/round43/combined_round43_summary.csv
- `combined_round43_summary_md_path`: /Users/haixin/Desktop/project_root/be2_periodic/reports/round43/combined_round43_summary.md

## Limitations

- Cross-grid diagnostics are not spatial convergence validation.
- True long-time validation remains outside this round.
- True large-grid validation remains outside this round.
- Broad parameter validation remains outside this round.
- Dirichlet/LGL validation remains outside this round.
