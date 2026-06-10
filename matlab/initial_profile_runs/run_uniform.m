this_dir = fileparts(mfilename('fullpath'));
addpath(this_dir);
init_opts = struct();
init_opts.seed = 20260607;
init_opts.theta0 = pi / 6;
init_opts.s0 = 0.45;
diagnostics = run_initial_profile_case('uniform', init_opts);
