%RUN_BE2_PERIODIC_MULTI_RESTART_CHAIN Round 40 restart-chain example.
%   Bounded workflow check only; not a fully production-validated simulation.
startup_be2();

chain = BE2_periodic_multi_restart_chain_test(struct('Nx', 8, 'Ny', 8, ...
    'total_steps', 8, 'segment_steps', 2, 'tolerance', 1.0e-9));

disp(chain);
