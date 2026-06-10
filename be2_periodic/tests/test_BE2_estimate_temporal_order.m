function diag = test_BE2_estimate_temporal_order()
%TEST_BE2_ESTIMATE_TEMPORAL_ORDER Artificial order estimates and warnings.
    dt_list = [0.2, 0.1];
    errors = struct();
    errors.q_l2 = [4.0, 1.0];
    errors.v_l2 = [2.0, 1.0];
    errors.p_l2 = [8.0, 2.0];
    errors.combined_l2 = [4.0, 1.0];
    orders = BE2_estimate_temporal_order(errors, dt_list);

    assert_close(orders.q_l2, 2.0, 1.0e-14, 'q_l2');
    assert_close(orders.v_l2, 1.0, 1.0e-14, 'v_l2');
    assert_close(orders.p_l2, 2.0, 1.0e-14, 'p_l2');
    assert_close(orders.combined_l2, 2.0, 1.0e-14, 'combined_l2');
    if ~orders.valid || ~isempty(orders.warnings)
        error('test_BE2_estimate_temporal_order:UnexpectedWarning', ...
            'valid artificial errors should not warn.');
    end

    bad = errors;
    bad.q_l2 = [0, 0];
    bad.v_l2 = [NaN, 1];
    bad.p_l2 = [1, 0];
    bad.combined_l2 = [1, 0.5];
    bad_orders = BE2_estimate_temporal_order(bad, dt_list);
    if bad_orders.valid || numel(bad_orders.warnings) < 3
        error('test_BE2_estimate_temporal_order:MissingWarning', ...
            'invalid errors should produce warnings.');
    end

    diag = struct();
    diag.second_order_q = orders.q_l2;
    diag.first_order_v = orders.v_l2;
    diag.second_order_combined = orders.combined_l2;
    diag.bad_valid = bad_orders.valid;
    diag.warning_count = numel(bad_orders.warnings);
end

function assert_close(actual, expected, tol, name)
    if abs(actual - expected) > tol
        error('test_BE2_estimate_temporal_order:Failed', ...
            '%s %.16e != %.16e within %.16e.', name, actual, expected, tol);
    end
end
