# L2 Verification Reporting Workflow

Round 35 converts the Round 34 L2-only verification protocol into a
reproducible reporting/export workflow.

The standard sequence is:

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

The workflow is report/export-only.  It does not add a production trajectory
runner, production stepper, or production Newton-GMRES solver.

Primary metrics are `q_l2`, `v_l2`, `vtilde_l2`, and `combined_qv_l2`.
Pressure diagnostics are exported separately.
