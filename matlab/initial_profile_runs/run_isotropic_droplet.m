this_dir = fileparts(mfilename('fullpath'));
addpath(this_dir);
init_opts = struct();
init_opts.seed = 20260607;
init_opts.radius = 0.45;
init_opts.interface_width = 0.08;
init_opts.s_inside = 0.45;
init_opts.s_outside = 0.02;
diagnostics = run_initial_profile_case('isotropic_droplet', init_opts);
