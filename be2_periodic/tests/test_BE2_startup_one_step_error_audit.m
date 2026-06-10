function diag = test_BE2_startup_one_step_error_audit()
%TEST_BE2_STARTUP_ONE_STEP_ERROR_AUDIT Round 32 startup one-step audit.
    audit = BE2_startup_one_step_error_audit(struct( ...
        'startup_audit_Nx', 4, 'startup_audit_Ny', 4, ...
        'startup_audit_dt_list', [1.0e-3, 5.0e-4, 2.5e-4]));
    summary = BE2_startup_consistency_report_summary(audit);

    names = {'q_errors', 'v_errors', 'vtilde_errors_if_available', ...
        'p_zero_mean_errors', 'gradp_errors'};
    for k = 1:numel(names)
        vals = audit.(names{k});
        if any(~isfinite(vals)) || any(vals < 0)
            error('test_BE2_startup_one_step_error_audit:BadErrors', ...
                '%s must be finite nonnegative.', names{k});
        end
    end
    if ~isfield(audit, 'q_orders') || ~isfield(audit, 'v_orders') || ...
            numel(audit.q_orders) ~= 2 || numel(audit.v_orders) ~= 2
        error('test_BE2_startup_one_step_error_audit:MissingOrders', ...
            'q/v orders must be reported.');
    end
    if audit.q_margin.min_distance_to_lower < 0.25 || ...
            audit.max_div_after_projection > 1.0e-8
        error('test_BE2_startup_one_step_error_audit:BadDiagnostics', ...
            'q margin or projection divergence is invalid.');
    end
    allowed = ["startup_one_step_second_order", ...
        "startup_one_step_first_order", ...
        "startup_parameter_mismatch_suspected", ...
        "startup_exact_comparison_not_applicable", ...
        "non_informative_roundoff", "unresolved"];
    if ~any(strcmp(audit.conclusion, allowed))
        error('test_BE2_startup_one_step_error_audit:BadConclusion', ...
            'invalid startup audit conclusion.');
    end

    diag = struct();
    diag.dt_list = audit.dt_list;
    diag.parameter_regime = audit.parameter_regime;
    diag.q_errors = audit.q_errors;
    diag.v_errors = audit.v_errors;
    diag.vtilde_errors = audit.vtilde_errors_if_available;
    diag.p_zero_mean_errors = audit.p_zero_mean_errors;
    diag.gradp_errors = audit.gradp_errors;
    diag.q_orders = audit.q_orders;
    diag.v_orders = audit.v_orders;
    diag.parameter_warning_present = audit.parameter_warning_present;
    diag.max_div_after_projection = summary.max_div_after_projection;
    diag.min_q_distance_to_lower = summary.min_q_distance_to_lower;
    diag.conclusion = audit.conclusion;
end
