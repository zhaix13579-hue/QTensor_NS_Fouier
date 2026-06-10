function diag = test_BE2_c24_nonzero_sensitivity()
%TEST_BE2_C24_NONZERO_SENSITIVITY Guard against silently dropping c24 terms.
    ops = BE2_periodic_operators(16, 16, 2*pi, 2*pi);
    opts = BE2_default_options(struct('debug_c24_zero', false));
    params_on = BE2_default_params(struct('c02', 2.0, 'c21', 0.21, 'c22', 0.16, 'c24', 0.05));
    params_off = params_on;
    params_off.c24 = 0;

    q = smooth_gradient_q(ops);
    h = smooth_direction(ops);

    mu_on = BE2_mu_plus(q, ops, params_on, opts);
    mu_off = BE2_mu_plus(q, ops, params_off, opts);
    dmu_on = BE2_Dmu_plus_jvp(q, h, ops, params_on, opts);
    dmu_off = BE2_Dmu_plus_jvp(q, h, ops, params_off, opts);

    mu_diff = norm(mu_on(:) - mu_off(:), 2);
    dmu_diff = norm(dmu_on(:) - dmu_off(:), 2);
    mu_rel = mu_diff / max(1, norm(mu_on(:), 2));
    dmu_rel = dmu_diff / max(1, norm(dmu_on(:), 2));

    assert_above(mu_diff, 1.0e-5, 'mu_plus c24 sensitivity');
    assert_above(dmu_diff, 1.0e-5, 'Dmu_plus c24 sensitivity');

    diag = struct();
    diag.mu_diff_norm = mu_diff;
    diag.Dmu_diff_norm = dmu_diff;
    diag.mu_relative_diff = mu_rel;
    diag.Dmu_relative_diff = dmu_rel;
    diag.c24_on = params_on.c24;
    diag.c24_off = params_off.c24;
end

function q = smooth_gradient_q(ops)
    X = ops.X;
    Y = ops.Y;
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 0.028 * sin(2 * X) .* cos(Y);
    q(:, :, 2) = 0.022 * cos(X + Y);
    q(:, :, 3) = 0.018 * sin(3 * X - Y);
    q(:, :, 4) = 0.014 * cos(2 * X + 2 * Y);
    q(:, :, 5) = 0.011 * sin(X - 3 * Y);
end

function h = smooth_direction(ops)
    X = ops.X;
    Y = ops.Y;
    h = zeros(ops.Ny, ops.Nx, 5);
    h(:, :, 1) = 0.009 * cos(X - Y);
    h(:, :, 2) = 0.008 * sin(2 * X + Y);
    h(:, :, 3) = 0.007 * cos(X + 2 * Y);
    h(:, :, 4) = 0.006 * sin(3 * X - Y);
    h(:, :, 5) = 0.005 * cos(2 * X - 2 * Y);
end

function assert_above(value, floor_value, name)
    if value <= floor_value
        error('test_BE2_c24_nonzero_sensitivity:Failed', ...
            '%s value %.16e <= %.16e', name, value, floor_value);
    end
end
