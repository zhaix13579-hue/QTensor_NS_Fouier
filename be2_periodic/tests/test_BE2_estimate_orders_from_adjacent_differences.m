function diag = test_BE2_estimate_orders_from_adjacent_differences()
%TEST_BE2_ESTIMATE_ORDERS_FROM_ADJACENT_DIFFERENCES Synthetic order audit.
    diffs = make_diffs([4, 1, 0.25], [2, 1, 0.5]);
    orders = BE2_estimate_orders_from_adjacent_differences(diffs, [2, 4, 8, 16], ...
        struct('ntime_order_roundoff_floor', 1.0e-14));
    if max(abs(orders.q_l2 - 2.0)) > 1.0e-14 || ...
            max(abs(orders.v_l2 - 1.0)) > 1.0e-14 || ...
            ~all(orders.valid_all)
        error('test_BE2_estimate_orders_from_adjacent_differences:WrongOrder', ...
            'synthetic first/second order sequences were not estimated correctly.');
    end

    bad = make_diffs([1, 0, NaN], [1, 2, Inf]);
    bad_orders = BE2_estimate_orders_from_adjacent_differences(bad, [2, 4, 8, 16], ...
        struct('ntime_order_roundoff_floor', 1.0e-14));
    if all(isfinite(bad_orders.q_l2)) || isempty(bad_orders.warnings)
        error('test_BE2_estimate_orders_from_adjacent_differences:MissingWarning', ...
            'zero/NaN/Inf or nonmonotone differences must produce warnings.');
    end

    diag = struct();
    diag.second_order_q = orders.q_l2;
    diag.first_order_v = orders.v_l2;
    diag.valid_all = orders.valid_all;
    diag.bad_q_orders = bad_orders.q_l2;
    diag.bad_warning_count = numel(bad_orders.warnings);
end

function diffs = make_diffs(qvals, vvals)
    diffs = struct();
    diffs.q_l2 = qvals;
    diffs.v_l2 = vvals;
    diffs.vtilde_l2 = qvals;
    diffs.combined_qv_l2 = qvals;
    diffs.p_zero_mean_l2 = qvals;
    diffs.gradp_l2 = qvals;
    diffs.ntime = [2, 4, 8];
    diffs.ntime_fine = [4, 8, 16];
    diffs.valid = true(1, 3);
    diffs.warnings = cell(1, 3);
end
