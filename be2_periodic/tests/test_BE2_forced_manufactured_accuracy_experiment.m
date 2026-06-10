function diag = test_BE2_forced_manufactured_accuracy_experiment()
%TEST_BE2_FORCED_MANUFACTURED_ACCURACY_EXPERIMENT Full Round 25 smoke report.
    report = BE2_forced_manufactured_accuracy_experiment(struct( ...
        'forced_manufactured_Nx', 4, 'forced_manufactured_Ny', 4, ...
        'forced_manufactured_T', 2.0e-3, ...
        'forced_manufactured_dt_list', [1.0e-3, 5.0e-4, 2.5e-4]));
    summary = BE2_forced_manufactured_report_summary(report);
    if ~all(report.solver_success)
        error('test_BE2_forced_manufactured_accuracy_experiment:SolverFailed', ...
            'not all forced manufactured steps succeeded.');
    end
    names = {'q_l2', 'v_l2', 'vtilde_l2', 'p_zero_mean_l2', 'gradp_l2'};
    for k = 1:numel(names)
        values = report.errors.(names{k});
        if any(~isfinite(values)) || any(values < 0)
            error('test_BE2_forced_manufactured_accuracy_experiment:BadErrors', ...
                '%s errors must be finite nonnegative.', names{k});
        end
    end
    if report.q_margin_summary.min_distance_to_lower < 0.25
        error('test_BE2_forced_manufactured_accuracy_experiment:BadQMargin', ...
            'q margin too small.');
    end
    if report.divergence_summary.max_div_after_projection > 1.0e-8
        error('test_BE2_forced_manufactured_accuracy_experiment:BadDivergence', ...
            'projected divergence too large.');
    end
    forbidden_claims = {'production-grade second-order validation completed', ...
        'production-grade velocity second-order verified'};
    for k = 1:numel(forbidden_claims)
        if contains(lower(report.notes), forbidden_claims{k})
            error('test_BE2_forced_manufactured_accuracy_experiment:ForbiddenClaim', ...
                'report notes must not claim production-grade validation.');
        end
    end

    diag = struct();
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
    diag.is_roundoff_limited = report.is_roundoff_limited;
    diag.max_div_after_projection = summary.max_div_after_projection;
    diag.min_q_distance_to_lower = summary.min_q_distance_to_lower;
    diag.notes = report.notes;
end
