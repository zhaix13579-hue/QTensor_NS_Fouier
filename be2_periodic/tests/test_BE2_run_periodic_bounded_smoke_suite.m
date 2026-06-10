function diag = test_BE2_run_periodic_bounded_smoke_suite()
%TEST_BE2_RUN_PERIODIC_BOUNDED_SMOKE_SUITE Round 38 n=4/n=8 suite.
    opts = BE2_make_periodic_solver_options(struct('save_lightweight', false));
    suite = BE2_run_periodic_bounded_smoke_suite(opts);
    required = {'cases', 'success_flags', 'reasons', ...
        'max_div_after_projection', 'min_q_margin', 'max_closure_iter', ...
        'max_closure_grad_norm', 'closure_failure_count', ...
        'newton_failure_count', 'max_residual_reduction_ratio', ...
        'runtime_total', 'conclusion'};
    for k = 1:numel(required)
        if ~isfield(suite, required{k})
            error('test_BE2_run_periodic_bounded_smoke_suite:MissingField', ...
                'suite.%s missing.', required{k});
        end
    end
    grids = [suite.cases.Nx];
    if numel(suite.cases) < 3 || ~any(grids == 4) || ~any(grids == 8)
        error('test_BE2_run_periodic_bounded_smoke_suite:MissingGrid', ...
            'suite must include n=4 and n=8 cases.');
    end
    if ~all(suite.success_flags) || ~all([suite.cases.threshold_pass]) || ...
            ~all(suite.final_state_finite)
        error('test_BE2_run_periodic_bounded_smoke_suite:SuiteFailed', ...
            'bounded suite cases must pass diagnostics.');
    end
    legal = ["bounded_periodic_smoke_passed", ...
        "bounded_periodic_smoke_failed", "closure_failure_detected", ...
        "newton_failure_detected", "projection_threshold_exceeded", ...
        "q_margin_threshold_exceeded", "unresolved"];
    if ~any(strcmp(string(suite.conclusion), legal))
        error('test_BE2_run_periodic_bounded_smoke_suite:IllegalConclusion', ...
            'suite conclusion is not legal.');
    end
    if suite.conclusion ~= "bounded_periodic_smoke_passed"
        error('test_BE2_run_periodic_bounded_smoke_suite:UnexpectedConclusion', ...
            'bounded suite should pass for default cases.');
    end

    diag = struct();
    diag.case_count = numel(suite.cases);
    diag.grid_values = unique(grids);
    diag.max_div_after_projection = suite.max_div_after_projection;
    diag.min_q_margin = suite.min_q_margin;
    diag.conclusion = suite.conclusion;
end
