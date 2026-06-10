%RUN_BE2_PERIODIC_STRESS_MATRIX_VALIDATION Round 41 stress matrix example.
%   Bounded representative stress matrix only; not a broad parameter scan.
startup_be2();

matrix = BE2_periodic_stress_matrix_validation(struct('Nx', 4, 'Ny', 4, ...
    'num_steps', 3, 'runtime_cap_seconds', 120));

disp(matrix);
