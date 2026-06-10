function diag = test_BE2_periodic_cross_grid_diagnostics_summary()
%TEST_BE2_PERIODIC_CROSS_GRID_DIAGNOSTICS_SUMMARY Round 43 trend summary.
    n8 = synthetic_case("n8", 8, true, "completed", ...
        "extended_bounded_long_run_passed");
    n16 = synthetic_case("n16", 16, true, "completed", ...
        "n16_bounded_long_run_passed");
    n32 = synthetic_case("n32", 32, true, "completed", ...
        "n32_capped_extended_completed");
    trend = BE2_periodic_cross_grid_diagnostics_summary({n8, n16, n32}, ...
        struct());
    required = {'grid_levels', 'steps_completed', 'runtime_total', ...
        'runtime_per_step', 'max_div_after_projection', 'min_q_margin', ...
        'max_closure_iter', 'max_closure_grad_norm', ...
        'max_newton_iterations', 'max_gmres_iterations', ...
        'closure_failure_count', 'newton_failure_count', ...
        'threshold_pass', 'conclusion', 'pressure_diagnostic_only', ...
        'production_validated', 'not_spatial_convergence_experiment'};
    require_fields(trend, required);
    legal = ["cross_grid_diagnostics_stable_in_bounded_runs", ...
        "n16_or_n32_runtime_cap_reached", "grid_level_failure_detected", ...
        "diagnostics_degrade_with_grid", "unresolved"];
    if ~any(strcmp(string(trend.conclusion), legal))
        error('test_BE2_periodic_cross_grid_diagnostics_summary:IllegalConclusion', ...
            'illegal cross-grid conclusion.');
    end
    if trend.conclusion ~= "cross_grid_diagnostics_stable_in_bounded_runs" || ...
            trend.production_validated || ~trend.pressure_diagnostic_only || ...
            ~trend.not_spatial_convergence_experiment
        error('test_BE2_periodic_cross_grid_diagnostics_summary:BadTrend', ...
            'stable trend policy failed.');
    end

    capped = synthetic_case("n32_cap", 32, false, ...
        "runtime_cap_reached", "n32_runtime_cap_reached");
    cap_trend = BE2_periodic_cross_grid_diagnostics_summary({n8, n16, capped}, ...
        struct());
    if cap_trend.conclusion ~= "n16_or_n32_runtime_cap_reached"
        error('test_BE2_periodic_cross_grid_diagnostics_summary:CapMissed', ...
            'runtime cap trend was not detected.');
    end

    diag = struct();
    diag.conclusion = trend.conclusion;
    diag.cap_conclusion = cap_trend.conclusion;
    diag.grid_count = numel(trend.grid_levels);
    diag.production_validated = trend.production_validated;
end

function s = synthetic_case(name, n, success, reason, conclusion)
    s = struct();
    s.case_name = string(name);
    s.Nx = n;
    s.Ny = n;
    s.num_steps_requested = 4;
    s.num_steps_completed = 4;
    s.success = success;
    s.reason = string(reason);
    s.conclusion = string(conclusion);
    s.runtime_total = n / 4;
    s.runtime_per_step = s.runtime_total / s.num_steps_completed;
    s.max_div_after_projection = 1.0e-7;
    s.min_q_margin = 0.3;
    s.max_closure_iter = 8;
    s.max_closure_grad_norm = 1.0e-7;
    s.closure_failure_count = 0;
    s.newton_failure_count = 0;
    s.max_newton_iterations = 2;
    s.max_gmres_iterations = 8;
    s.threshold_pass = success;
end

function require_fields(s, names)
    for k = 1:numel(names)
        if ~isfield(s, names{k})
            error('test_BE2_periodic_cross_grid_diagnostics_summary:MissingField', ...
                'missing %s.', names{k});
        end
    end
end
