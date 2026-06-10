function diag = test_BE2_pressure_error_diagnostics()
%TEST_BE2_PRESSURE_ERROR_DIAGNOSTICS Gauge and gradient pressure diagnostics.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params();
    opts = BE2_default_options();
    p_ref = 0.1 * sin(ops.X) + 0.05 * cos(ops.Y);

    perr_const = BE2_pressure_error_diagnostics(p_ref + 3.0, p_ref, ops, params, opts);
    assert_close(perr_const.zero_mean_l2, 0, 1.0e-14, 'zero_mean_l2 constant');
    assert_close(perr_const.gradient_l2, 0, 1.0e-14, 'gradient_l2 constant');
    assert_close(perr_const.gauge_shift, 3.0, 1.0e-14, 'gauge shift');

    amp = 0.03;
    p_num = p_ref + amp * sin(ops.X);
    perr = BE2_pressure_error_diagnostics(p_num, p_ref, ops, params, opts);
    zm = amp * sin(ops.X);
    [gx, gy] = BE2_periodic_gradient(zm, ops);
    grad = cat(3, gx, gy);
    expected_zero_mean = sqrt(mean(zm(:).^2));
    expected_grad = sqrt(mean(grad(:).^2));
    assert_close(perr.zero_mean_l2, expected_zero_mean, 1.0e-14, 'zero_mean_l2 sine');
    assert_close(perr.gradient_l2, expected_grad, 1.0e-14, 'gradient_l2 sine');
    if any(~isfinite([perr.raw_l2, perr.zero_mean_l2, perr.gradient_l2, ...
            perr.raw_linf, perr.zero_mean_linf, perr.gradient_linf]))
        error('test_BE2_pressure_error_diagnostics:NonFinite', ...
            'pressure diagnostics contain NaN/Inf.');
    end

    diag = struct();
    diag.constant_zero_mean_l2 = perr_const.zero_mean_l2;
    diag.constant_gradient_l2 = perr_const.gradient_l2;
    diag.gauge_shift = perr_const.gauge_shift;
    diag.sine_zero_mean_l2 = perr.zero_mean_l2;
    diag.sine_gradient_l2 = perr.gradient_l2;
    diag.sine_zero_mean_linf = perr.zero_mean_linf;
    diag.sine_gradient_linf = perr.gradient_linf;
end

function assert_close(actual, expected, tol, name)
    if abs(actual - expected) > tol
        error('test_BE2_pressure_error_diagnostics:Failed', ...
            '%s %.16e != %.16e within %.16e.', name, actual, expected, tol);
    end
end
