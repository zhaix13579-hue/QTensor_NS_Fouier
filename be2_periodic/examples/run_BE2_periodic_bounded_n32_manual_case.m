%RUN_BE2_PERIODIC_BOUNDED_N32_MANUAL_CASE Manual Round 40 n=32 smoke.
%   This is not part of the default test suite and is not production validation.
startup_be2();

case32 = BE2_run_periodic_bounded_n32_manual_case(struct('Nx', 32, ...
    'Ny', 32, 'num_steps', 2, 'save_lightweight', true, ...
    'runtime_cap_seconds', 120));

disp(case32);
