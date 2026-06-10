% This is a manual L2 verification experiment, not a production trajectory runner.
% Round 34 manual example for a higher spatial resolution periodic smoke.

startup_be2;

opts = struct();
opts.l2_verification_Nx = 31;
opts.l2_verification_Ny = 31;
opts.l2_verification_T = 2.0e-3;
opts.l2_ntime_list = [2, 4, 8, 16];
opts.l2_case_names = {'case_03_mixed_qv_coupled'};
opts.primary_order_lower_bound = 1.85;
opts.primary_order_upper_bound = 2.15;

report = BE2_complete_scheme_full_parameter_startup_L2_experiment(opts);
summary = BE2_l2_verification_report_summary(report);

disp(summary);
