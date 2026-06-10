function diag = test_BE2_l2_order_acceptance_check()
%TEST_BE2_L2_ORDER_ACCEPTANCE_CHECK Round 34 acceptance logic.
    second = artificial_report([4, 1, 0.25], [2, 2], [50, 40, 30]);
    accept_second = BE2_l2_order_acceptance_check(second);
    if ~accept_second.primary_L2_pass
        error('test_BE2_l2_order_acceptance_check:SecondOrderFailed', ...
            'artificial second-order report should pass.');
    end
    if ~accept_second.pressure_diagnostic_only
        error('test_BE2_l2_order_acceptance_check:PressurePolicy', ...
            'pressure must be diagnostic-only.');
    end

    first = artificial_report([4, 2, 1], [1, 1], [1.0e-8, 5.0e-9, 2.5e-9]);
    accept_first = BE2_l2_order_acceptance_check(first);
    if accept_first.primary_L2_pass
        error('test_BE2_l2_order_acceptance_check:FirstOrderPassed', ...
            'artificial first-order report should fail.');
    end

    nonmono = artificial_report([4, 1, 2], [2, 2], [0, 0, 0]);
    accept_nonmono = BE2_l2_order_acceptance_check(nonmono);
    if accept_nonmono.primary_L2_pass || ...
            ~any(strcmp(accept_nonmono.warning_list, ...
            'primary_errors_not_monotone_decreasing'))
        error('test_BE2_l2_order_acceptance_check:NonmonotoneWarning', ...
            'nonmonotone primary errors should warn and fail.');
    end

    diag = struct();
    diag.second_order_pass = accept_second.primary_L2_pass;
    diag.first_order_pass = accept_first.primary_L2_pass;
    diag.nonmonotone_pass = accept_nonmono.primary_L2_pass;
    diag.pressure_diagnostic_only = accept_second.pressure_diagnostic_only;
    diag.second_reason = accept_second.reason;
    diag.first_reason = accept_first.reason;
    diag.nonmonotone_reason = accept_nonmono.reason;
end

function report = artificial_report(primary_errors, primary_orders, pressure_errors)
    report = struct();
    report.errors = struct();
    report.errors.q_l2 = primary_errors;
    report.errors.v_l2 = 2 .* primary_errors;
    report.errors.vtilde_l2 = 3 .* primary_errors;
    report.errors.combined_qv_l2 = sqrt(report.errors.q_l2.^2 + report.errors.v_l2.^2);
    report.errors.p_zero_mean_l2 = pressure_errors;
    report.errors.gradp_l2 = pressure_errors;
    report.orders = struct();
    report.orders.q_l2 = primary_orders;
    report.orders.v_l2 = primary_orders;
    report.orders.vtilde_l2 = primary_orders;
    report.orders.combined_qv_l2 = primary_orders;
    report.orders.p_zero_mean_l2 = [-10, -10];
    report.orders.gradp_l2 = [-10, -10];
    report.max_qbar_projection_count = 0;
    report.max_div_after_projection = 1.0e-12;
    report.q_admissible = true;
    report.solver_success = true(1, 3);
end
