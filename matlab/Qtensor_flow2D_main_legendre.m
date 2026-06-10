%*************************************************************************
% Dirichlet Q-tensor flow with LGL collocation.
%*************************************************************************
clear; clc

params = struct();
params.n = 31;
params.Length = 2;
params.time = 10;
params.ntime = 10000;
params.bc_kind = 'smooth_demo';
params.initial_profile = 'smooth';

run_opts = BE_default_run_options_legendre();
run_opts.enable_steady_stop = true;
run_opts.steady_q_rel_tol = 1e-10;
run_opts.steady_energy_rel_tol = 1e-12;
run_opts.steady_patience = 20;
run_opts.steady_min_steps = 1000;
run_opts.steady_use_energy = true;
run_opts.steady_energy_stride = 10;
run_opts.energy_stride = 10;
run_opts.print_stride = 50;
run_opts.eigen_diagnostic_stride = 50;
run_opts.compute_closure_eigs = false;
run_opts.save_closure_blocks = false;
run_opts.save_step_stride = 100;
run_opts.save_latest_every_step = true;
run_opts.latest_save_mode = 'state_only';
run_opts.diagnostics_csv_stride = 10;

solver_opts = struct();
solver_opts.verbose = false;
solver_opts.newton_rel_tol = 1e-8;
solver_opts.newton_abs_tol = 1e-10;
solver_opts.gmres_tol = 1e-8;
solver_opts.gmres_restart = [];
solver_opts.gmres_max_outer = 100;
solver_opts.use_parallel_closure = 'auto';
solver_opts.parallel_threshold = 512;
solver_opts.auto_start_parallel_pool = false;

init_opts = struct('seed', 20260607);

diagnostics = run_dirichlet_legendre_case(params, run_opts, solver_opts, init_opts);
