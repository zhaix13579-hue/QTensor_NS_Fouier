% This is a manual experiment script, not a production trajectory runner.
% Round 31 n=31 ntime-doubling self-convergence example.

startup_be2

opts = BE2_default_options();
opts.Nx = 31;
opts.Ny = 31;
opts.T = 2.0e-3;
opts.ntime_list = [2, 4, 8, 16, 32, 64, 128, 256, 512];
opts.startup_policy = "fft_first_order_startup";
opts.run_spatial_check = false;

report = BE2_ntime_doubling_self_convergence_experiment(opts);
summary = BE2_ntime_doubling_report_summary(report);
disp(summary)
