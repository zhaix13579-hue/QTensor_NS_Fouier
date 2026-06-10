this_dir = fileparts(mfilename('fullpath'));
addpath(this_dir);
init_opts = struct();
init_opts.seed = 1;
init_opts.centers = [-0.35, 0; 0.35, 0];
init_opts.charges = [0.5, -0.5];
init_opts.core_radius = 0.08;
diagnostics = run_initial_profile_case('defect_pair_pm', init_opts);
