this_dir = fileparts(mfilename('fullpath'));
addpath(this_dir);
init_opts = struct();
init_opts.seed = 20260607;
init_opts.velocity_amplitude = 0.01;
init_opts.velocity_modes = 3;
diagnostics = run_initial_profile_case('random_divfree_velocity', init_opts);
