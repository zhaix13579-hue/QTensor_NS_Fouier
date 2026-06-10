%RUN_BE2_PERIODIC_COMPACT_PARAMETER_SWEEP Round 40 compact sweep example.
%   Bounded workflow check only; not a broad parameter validation.
startup_be2();

sweep = BE2_periodic_compact_parameter_sweep(struct('Nx', 4, 'Ny', 4, ...
    'num_steps', 3));

disp(sweep);
