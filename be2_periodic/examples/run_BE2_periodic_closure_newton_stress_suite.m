%RUN_BE2_PERIODIC_CLOSURE_NEWTON_STRESS_SUITE Round 40 stress example.
%   Bounded workflow check only; does not change closure/Newton formulas.
startup_be2();

stress = BE2_periodic_closure_newton_stress_suite(struct('Nx', 4, ...
    'Ny', 4, 'num_steps', 2));

disp(stress);
