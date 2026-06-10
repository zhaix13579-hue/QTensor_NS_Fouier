function diag = test_BE2_exact_history_self_convergence_experiment()
%TEST_BE2_EXACT_HISTORY_SELF_CONVERGENCE_EXPERIMENT Controlled Cauchy audit.
    report = BE2_exact_history_self_convergence_experiment(struct( ...
        'exact_history_Nx', 4, 'exact_history_Ny', 4, ...
        'exact_history_T', 2.0e-3, ...
        'exact_history_ntime_list', [2, 4, 8, 16]));
    summary = BE2_startup_consistency_report_summary(report);

    names = {'q_l2', 'v_l2', 'vtilde_l2', 'combined_qv_l2'};
    for k = 1:numel(names)
        vals = report.diffs.(names{k});
        if any(~isfinite(vals)) || any(vals < 0)
            error('test_BE2_exact_history_self_convergence_experiment:BadDiffs', ...
                '%s adjacent differences must be finite nonnegative.', names{k});
        end
    end
    if ~all(report.solver_success) || report.q_margin_min < 0.25 || ...
            report.max_div_after_projection > 1.0e-10 || ...
            report.max_qbar_projection_count ~= 0
        error('test_BE2_exact_history_self_convergence_experiment:BadDiagnostics', ...
            'solver, q margin, divergence, or qbar projection diagnostics are invalid.');
    end
    if numel(report.orders.q_l2) ~= 2 || numel(report.orders.v_l2) ~= 2
        error('test_BE2_exact_history_self_convergence_experiment:MissingOrders', ...
            'exact-history Cauchy orders must be computed.');
    end
    allowed = ["ntime_doubling_framework_recovers_second_order_with_exact_history", ...
        "ntime_doubling_framework_problem_detected", ...
        "non_informative_roundoff", "unresolved"];
    if ~any(strcmp(report.conclusion, allowed))
        error('test_BE2_exact_history_self_convergence_experiment:BadConclusion', ...
            'invalid exact-history conclusion.');
    end

    diag = struct();
    diag.ntime_list = report.ntime_list;
    diag.dt_list = report.dt_list;
    diag.q_diffs = summary.q_diffs;
    diag.v_diffs = summary.v_diffs;
    diag.vtilde_diffs = summary.vtilde_diffs;
    diag.combined_qv_diffs = summary.combined_qv_diffs;
    diag.q_orders = summary.q_orders;
    diag.v_orders = summary.v_orders;
    diag.vtilde_orders = summary.vtilde_orders;
    diag.combined_qv_orders = summary.combined_qv_orders;
    diag.max_div_after_projection = summary.max_div_after_projection;
    diag.min_q_distance_to_lower = summary.min_q_distance_to_lower;
    diag.conclusion = report.conclusion;
end
