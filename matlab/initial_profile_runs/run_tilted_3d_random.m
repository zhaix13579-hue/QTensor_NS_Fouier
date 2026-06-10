this_dir = fileparts(mfilename('fullpath'));
addpath(this_dir);
init_opts = struct();
init_opts.seed = 20260607;
init_opts.angle_amplitude = 0.08;
diagnostics = run_initial_profile_case('tilted_3d_random', init_opts);
