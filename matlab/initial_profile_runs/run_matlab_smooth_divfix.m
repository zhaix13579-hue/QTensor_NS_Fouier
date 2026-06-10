this_dir = fileparts(mfilename('fullpath'));
addpath(this_dir);
init_opts = struct();
init_opts.seed = 20260607;
diagnostics = run_initial_profile_case('matlab_smooth_divfix', init_opts);
