function diag = test_BE2_continuous_forced_accuracy_experiment()
%TEST_BE2_CONTINUOUS_FORCED_ACCURACY_EXPERIMENT Round 26 smoke trend.
    report = BE2_continuous_forced_accuracy_experiment(struct( ...
        'continuous_forced_Nx', 4, 'continuous_forced_Ny', 4, ...
        'continuous_forced_T', 4.0e-3, ...
        'continuous_forced_dt_list', [1.0e-3, 5.0e-4, 2.5e-4], ...
        'continuous_forced_model', 'velocity_pressure_only'));
    summary = BE2_continuous_forced_report_summary(report);
    if ~all(report.solver_success)
        error('test_BE2_continuous_forced_accuracy_experiment:SolverFailed', ...
            'not all continuous forced smoke steps succeeded.');
    end
    names = {'q_l2', 'v_l2', 'vtilde_l2', 'p_zero_mean_l2', 'gradp_l2'};
    for k = 1:numel(names)
        values = report.errors.(names{k});
        if any(~isfinite(values)) || any(values < 0)
            error('test_BE2_continuous_forced_accuracy_experiment:BadErrors', ...
                '%s errors must be finite nonnegative.', names{k});
        end
    end
    if report.divergence_summary.max_div_after_projection > 1.0e-10 || ...
            report.q_margin_summary.min_distance_to_lower < 0.25
        error('test_BE2_continuous_forced_accuracy_experiment:BadDiagnostics', ...
            'divergence or q margin diagnostics are invalid.');
    end
    if ~report.is_informative || any(report.v_orders < 1.8)
        error('test_BE2_continuous_forced_accuracy_experiment:WeakVelocityTrend', ...
            'velocity_pressure_only smoke should show a clear velocity trend.');
    end
    if contains(lower(report.notes), 'production-grade be2 claim completed')
        error('test_BE2_continuous_forced_accuracy_experiment:ForbiddenClaim', ...
            'report notes must not claim production-grade validation.');
    end

    diag = struct();
    diag.model = report.model;
    diag.dt_list = report.dt_list;
    diag.q_errors = report.errors.q_l2;
    diag.v_errors = report.errors.v_l2;
    diag.vtilde_errors = report.errors.vtilde_l2;
    diag.p_zero_mean_errors = report.errors.p_zero_mean_l2;
    diag.gradp_errors = report.errors.gradp_l2;
    diag.q_orders = report.q_orders;
    diag.v_orders = report.v_orders;
    diag.vtilde_orders = report.vtilde_orders;
    diag.is_informative = report.is_informative;
    diag.max_div_after_projection = summary.max_div_after_projection;
    diag.min_q_distance_to_lower = summary.min_q_distance_to_lower;
    diag.notes = report.notes;
end

