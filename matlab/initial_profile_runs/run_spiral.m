this_dir = fileparts(mfilename('fullpath'));
addpath(this_dir);
init_opts = struct();
init_opts.seed = 20260607;
init_opts.spiral_alpha = 2.0;
init_opts.spiral_beta = 1.0;
diagnostics = run_initial_profile_case('spiral', init_opts);
