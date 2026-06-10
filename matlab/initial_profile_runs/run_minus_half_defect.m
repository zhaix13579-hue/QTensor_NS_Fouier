this_dir = fileparts(mfilename('fullpath'));
addpath(this_dir);
init_opts = struct();
init_opts.seed = 1;
init_opts.core_radius = 0.08;
init_opts.s0 = 0.45;
diagnostics = run_initial_profile_case('minus_half_defect', init_opts);
