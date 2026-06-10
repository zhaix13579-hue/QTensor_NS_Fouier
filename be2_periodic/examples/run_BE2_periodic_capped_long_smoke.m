%RUN_BE2_PERIODIC_CAPPED_LONG_SMOKE Round 41 capped long-run example.
%   Bounded workflow check only; not a fully production-validated simulation.
startup_be2();

longrun = BE2_run_periodic_capped_long_smoke(struct('Nx', 8, 'Ny', 8, ...
    'num_steps', 32, 'runtime_cap_seconds', 600, ...
    'save_lightweight', true, 'save_restart_history', true, ...
    'output_stride', 4));

disp(longrun);
