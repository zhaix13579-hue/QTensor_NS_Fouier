% Round 35 L2 verification export workflow.
% This is a reporting/export example, not a production trajectory runner.

startup_be2;

opts = struct();
opts.l2_verification_Nx = 4;
opts.l2_verification_Ny = 4;
opts.l2_verification_T = 2.0e-3;
opts.l2_ntime_list = [2, 4, 8];

report = BE2_complete_scheme_full_parameter_startup_L2_experiment(opts);
summary = BE2_l2_verification_report_summary(report);
exports = BE2_export_l2_verification_tables(report, opts);
md = BE2_make_l2_verification_markdown_report(report, exports, opts);
tex = BE2_make_l2_verification_latex_tables(report, exports, opts);
plot_data = BE2_make_l2_verification_plot_data(report, exports, opts);
bundle = BE2_l2_verification_reproducibility_bundle(opts);

disp(summary);
disp(exports.paths);
disp(md.path);
disp(tex.paths);
disp(plot_data.paths);
disp(bundle.reproducibility_markdown_path);
