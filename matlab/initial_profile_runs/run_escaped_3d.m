this_dir = fileparts(mfilename('fullpath'));
addpath(this_dir);
init_opts = struct();
init_opts.seed = 20260607;
init_opts.beta0 = 0.35;
init_opts.sigma = 0.45;
diagnostics = run_initial_profile_case('escaped_3d', init_opts);
