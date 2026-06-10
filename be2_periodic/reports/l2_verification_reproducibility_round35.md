# Round 35 L2 Verification Reproducibility

Run from MATLAB with the BE2 periodic project as current folder:

```matlab
startup_be2
opts = struct('l2_verification_Nx', 4, 'l2_verification_Ny', 4, ...
    'l2_verification_T', 2.0e-3, 'l2_ntime_list', [2, 4, 8]);
report = BE2_complete_scheme_full_parameter_startup_L2_experiment(opts);
summary = BE2_l2_verification_report_summary(report);
exports = BE2_export_l2_verification_tables(report, opts);
md = BE2_make_l2_verification_markdown_report(report, exports, opts);
tex = BE2_make_l2_verification_latex_tables(report, exports, opts);
plot_data = BE2_make_l2_verification_plot_data(report, exports, opts);
```

Manual higher-resolution command:

```matlab
run('be2_periodic/examples/run_BE2_L2_verification_n31.m')
```

n=31 is a manual verification experiment and is not part of the default test suite.

Generated artifact paths:
- Markdown summary: `/Users/haixin/Desktop/project_root/be2_periodic/reports/l2_verification_summary_round35.md`
- Primary order TeX: `/Users/haixin/Desktop/project_root/be2_periodic/reports/l2_verification_primary_orders_table.tex`
- Acceptance TeX: `/Users/haixin/Desktop/project_root/be2_periodic/reports/l2_verification_acceptance_table.tex`
- Plot data CSV: `/Users/haixin/Desktop/project_root/be2_periodic/reports/l2_verification_plot_data.csv`

This reporting bundle is not a production runner.
