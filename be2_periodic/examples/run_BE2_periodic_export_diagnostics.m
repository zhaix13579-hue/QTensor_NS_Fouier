function exports = run_BE2_periodic_export_diagnostics()
%RUN_BE2_PERIODIC_EXPORT_DIAGNOSTICS Export bounded run diagnostics.
%   This is a bounded production-candidate periodic diagnostics example, not a fully production-validated simulation.
    startup_be2();
    opts = BE2_make_periodic_solver_options(struct( ...
        'Nx', 4, 'Ny', 4, 'num_steps', 3, ...
        'save_lightweight', false));
    [result, run_info] = BE2_run_periodic_case(opts);
    exports = BE2_export_periodic_run_history(result, run_info, opts);
end
