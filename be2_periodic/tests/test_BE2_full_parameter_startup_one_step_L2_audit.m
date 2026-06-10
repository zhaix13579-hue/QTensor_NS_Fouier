function diag = test_BE2_full_parameter_startup_one_step_L2_audit()
%TEST_BE2_FULL_PARAMETER_STARTUP_ONE_STEP_L2_AUDIT Round 33 L2 audit.
    audit = BE2_full_parameter_startup_one_step_L2_audit(struct( ...
        'full_parameter_startup_Nx', 4, ...
        'full_parameter_startup_Ny', 4, ...
        'full_parameter_startup_dt_list', [1.0e-3, 5.0e-4, 2.5e-4]));
    summary = BE2_round33_report_summary(audit);

    vals = [audit.q_l2_errors(:); audit.v_l2_errors(:); ...
        audit.vtilde_l2_errors(:); audit.combined_qv_l2_errors(:)];
    if any(~isfinite(vals))
        error('test_BE2_full_parameter_startup_one_step_L2_audit:NonFiniteErrors', ...
            'startup L2 audit produced nonfinite primary errors.');
    end
    order_vals = [audit.q_l2_orders(:); audit.v_l2_orders(:); ...
        audit.vtilde_l2_orders(:); audit.combined_qv_l2_orders(:)];
    if any(~isfinite(order_vals))
        error('test_BE2_full_parameter_startup_one_step_L2_audit:NonFiniteOrders', ...
            'startup L2 audit produced nonfinite primary orders.');
    end
    if isfield(audit.errors, 'combined_qv_l2') && ...
            isfield(audit.errors, 'p_zero_mean_l2')
        expected = sqrt(audit.errors.q_l2.^2 + audit.errors.v_l2.^2);
        if norm(audit.errors.combined_qv_l2(:) - expected(:), inf) > 1.0e-15
            error('test_BE2_full_parameter_startup_one_step_L2_audit:PressureInCombined', ...
                'combined q/v L2 norm must exclude pressure.');
        end
    end
    allowed = ["full_parameter_startup_L2_second_order", ...
        "full_parameter_startup_L2_below_second_order", ...
        "solver_tolerance_limited", ...
        "non_informative_roundoff", ...
        "unresolved"];
    if ~any(strcmp(audit.conclusion, allowed))
        error('test_BE2_full_parameter_startup_one_step_L2_audit:BadConclusion', ...
            'invalid startup L2 audit conclusion.');
    end

    diag = struct();
    diag.dt_list = summary.dt_list;
    diag.q_l2_errors = summary.q_l2_errors;
    diag.v_l2_errors = summary.v_l2_errors;
    diag.vtilde_l2_errors = summary.vtilde_l2_errors;
    diag.combined_qv_l2_errors = summary.combined_qv_l2_errors;
    diag.q_l2_orders = summary.q_l2_orders;
    diag.v_l2_orders = summary.v_l2_orders;
    diag.vtilde_l2_orders = summary.vtilde_l2_orders;
    diag.combined_qv_l2_orders = summary.combined_qv_l2_orders;
    diag.max_div_after_projection = summary.max_div_after_projection;
    diag.min_q_distance_to_lower = summary.min_q_distance_to_lower;
    diag.conclusion = summary.conclusion;
end
