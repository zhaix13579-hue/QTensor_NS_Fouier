this_dir = fileparts(mfilename('fullpath'));
addpath(this_dir);
init_opts = struct();
init_opts.seed = 1;
init_opts.charge = 1;
init_opts.core_radius = 0.08;
diagnostics = run_initial_profile_case('integer_vortex', init_opts);
