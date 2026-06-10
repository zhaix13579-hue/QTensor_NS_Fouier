function summary = BE2_closure_parfor_round52_status(opts)
%BE2_CLOSURE_PARFOR_ROUND52_STATUS Preserve Round 51 closure conclusion.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    summary = struct();
    summary.round51_n32_speedup_available = true;
    summary.round51_n32_best_speedup_excluding_pool = 1.635003432885053;
    summary.closure_parfor_default_on = logical(opts.use_closure_parfor);
    summary.recommendation = "medium_large_grid_opt_in";
    summary.no_larger_grid_requested = true;
    summary.reason = "user_requested_no_more_larger_closure_tests";
    summary.no_round52_larger_grid_benchmark = true;
    summary.production_validated = false;
    summary.pressure_diagnostic_only = true;
end
