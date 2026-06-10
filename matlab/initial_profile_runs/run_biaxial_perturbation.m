this_dir = fileparts(mfilename('fullpath'));
addpath(this_dir);
init_opts = struct();
init_opts.seed = 20260607;
init_opts.noise_amplitude = 0.01;
diagnostics = run_initial_profile_case('biaxial_perturbation', init_opts);
