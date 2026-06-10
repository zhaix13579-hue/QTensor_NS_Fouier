this_dir = fileparts(mfilename('fullpath'));
addpath(this_dir);
init_opts = struct();
init_opts.seed = 20260607;
init_opts.interface_width = 0.08;
init_opts.theta_left = 0;
init_opts.theta_right = pi / 2;
diagnostics = run_initial_profile_case('stripe_interface', init_opts);
