%RUN_BE2_PERIODIC_STATUS_SUMMARY Round 39 status summary example.
%   This reports production-candidate status without claiming full validation.
startup_be2();

case16 = BE2_run_periodic_bounded_n16_case(struct('Nx', 16, 'Ny', 16, ...
    'num_steps', 4, 'save_lightweight', true));
status = BE2_periodic_solver_status_summary(struct( ...
    'n16_conclusion', case16.conclusion));

disp(status);
