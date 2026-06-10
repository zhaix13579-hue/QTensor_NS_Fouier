%RUN_BE2_PERIODIC_BOUNDED_N16_CASE Round 39 n=16 bounded smoke example.
%   This is a bounded production-candidate workflow check, not a fully
%   production-validated simulation.
startup_be2();

case16 = BE2_run_periodic_bounded_n16_case(struct('Nx', 16, 'Ny', 16, ...
    'num_steps', 4, 'save_lightweight', true));

disp(case16);
