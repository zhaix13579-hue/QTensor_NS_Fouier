this_dir = fileparts(mfilename('fullpath'));
addpath(this_dir);
init_opts = struct();
init_opts.seed = 20260607;
init_opts.angle_amplitude = 0.2;
init_opts.scalar_amplitude = 0.03;
diagnostics = run_initial_profile_case('smooth_random_director', init_opts);
