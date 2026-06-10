%RUN_BE2_PERIODIC_N32_CAPPED_MANUAL_SMOKE Manual Round 41 n=32 example.
%   Manual bounded smoke only; not large-grid production validation.
startup_be2();

case32 = BE2_run_periodic_n32_capped_manual_smoke(struct('Nx', 32, ...
    'Ny', 32, 'num_steps', 4, 'runtime_cap_seconds', 900, ...
    'save_lightweight', true, 'save_restart_history', true, ...
    'output_stride', 1));

disp(case32);
