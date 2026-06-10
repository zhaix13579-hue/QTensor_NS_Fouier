this_dir = fileparts(mfilename('fullpath'));
addpath(this_dir);
init_opts = struct();
init_opts.seed = 20260607;
init_opts.small_s = 1e-3;
diagnostics = run_initial_profile_case('isotropic', init_opts);
