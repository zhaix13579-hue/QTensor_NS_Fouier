function diag = test_BE2_full_continuous_forced_accuracy_experiment()
%TEST_BE2_FULL_CONTINUOUS_FORCED_ACCURACY_EXPERIMENT Round 30 trend smoke.
    report = BE2_full_continuous_forced_accuracy_experiment(struct( ...
        'full_continuous_forced_Nx', 4, 'full_continuous_forced_Ny', 4, ...
        'full_continuous_forced_T', 2.0e-3, ...
        'full_continuous_forced_dt_list', [1.0e-3, 5.0e-4, 2.5e-4], ...
        'manufactured_q_amplitude', 1.0e-3));
    summary = BE2_full_continuous_forced_report_summary(report);
    if ~all(report.solver_success)
        error('test_BE2_full_continuous_forced_accuracy_experiment:SolverFailed', ...
            'not all full continuous forced smoke runs succeeded.');
    end
    names = {'q_l2', 'v_l2', 'vtilde_l2', 'p_zero_mean_l2', 'gradp_l2', ...
        'combined_qv_l2'};
    for k = 1:numel(names)
        values = report.errors.(names{k});
        if any(~isfinite(values)) || any(values < 0)
            error('test_BE2_full_continuous_forced_accuracy_experiment:BadErrors', ...
                '%s errors must be finite nonnegative.', names{k});
        end
    end
    if report.Nx > 8 || report.Ny > 8 || report.T > 1.0e-2
        error('test_BE2_full_continuous_forced_accuracy_experiment:TooLarge', ...
            'Round 30 accuracy experiment must remain a small smoke run.');
    end
    if report.divergence_summary.max_div_after_projection > 1.0e-10 || ...
            report.q_margin_summary.min_distance_to_lower < 0.25 || ...
            report.projection_summary.max_qbar_projection_count ~= 0
        error('test_BE2_full_continuous_forced_accuracy_experiment:BadDiagnostics', ...
            'divergence, q margin, or projection diagnostics are invalid.');
    end
    if ~isfield(report, 'q_orders') || ~isfield(report, 'v_orders') || ...
            numel(report.q_orders) ~= 2 || numel(report.v_orders) ~= 2
        error('test_BE2_full_continuous_forced_accuracy_experiment:MissingOrders', ...
            'q/v orders must be reported.');
    end
    if contains(lower(report.notes), 'production-grade validation completed') || ...
            contains(lower(report.notes), 'production-grade full be2')
        error('test_BE2_full_continuous_forced_accuracy_experiment:ForbiddenClaim', ...
            'report notes must not claim production-grade validation.');
    end

    diag = struct();
    diag.model = report.model;
    diag.dt_list = report.dt_list;
    diag.T = report.T;
    diag.startup_mode = report.startup_mode;
    diag.q_errors = report.q_errors;
    diag.v_errors = report.v_errors;
    diag.vtilde_errors = report.vtilde_errors;
    diag.p_zero_mean_errors = report.p_zero_mean_errors;
    diag.gradp_errors = report.gradp_errors;
    diag.combined_qv_errors = report.combined_qv_errors;
    diag.q_orders = report.q_orders;
    diag.v_orders = report.v_orders;
    diag.vtilde_orders = report.vtilde_orders;
    diag.combined_qv_orders = report.combined_qv_orders;
    diag.is_informative = report.is_informative;
    diag.max_div_after_projection = summary.max_div_after_projection;
    diag.min_q_distance_to_lower = summary.min_q_distance_to_lower;
    diag.max_qbar_projection_count = summary.max_qbar_projection_count;
    diag.notes = report.notes;
end
