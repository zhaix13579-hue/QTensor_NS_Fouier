%RUN_BE2_PERIODIC_RESTART_EQUIVALENCE Round 39 restart equivalence example.
%   This is a bounded production-candidate workflow check, not a fully
%   production-validated simulation.
startup_be2();

opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4, ...
    'num_steps', 6, 'save_lightweight', false));
eq = BE2_periodic_restart_equivalence_test(struct('Nx', opts.Nx, ...
    'Ny', opts.Ny, 'num_steps_total', 6, 'split_step', 3, ...
    'tolerance', 1.0e-10));

disp(eq);
