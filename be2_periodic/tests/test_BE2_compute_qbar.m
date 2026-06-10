function diag = test_BE2_compute_qbar()
%TEST_BE2_COMPUTE_QBAR Verify second-order qbar extrapolation policy.
    ops = BE2_periodic_operators(12, 10, 2*pi, 2*pi);

    q_const = zeros(ops.Ny, ops.Nx, 5);
    for comp = 1:5
        q_const(:, :, comp) = 0.01 * comp;
    end
    [qbar_const, info_const] = BE2_compute_qbar(q_const, q_const);
    const_error = norm(qbar_const(:) - q_const(:), inf);
    assert_below(const_error, 5e-16, 'constant qbar');

    dts = [0.2, 0.1, 0.05, 0.025];
    errors = zeros(size(dts));
    t_n = 0.7;
    spatial = smooth_spatial_basis(ops);
    for k = 1:numel(dts)
        dt = dts(k);
        q_cur = time_field(spatial, t_n);
        q_prev = time_field(spatial, t_n - dt);
        q_exact_half = time_field(spatial, t_n + 0.5 * dt);
        qbar = BE2_compute_qbar(q_cur, q_prev);
        errors(k) = norm(qbar(:) - q_exact_half(:), 2) / max(1, norm(q_exact_half(:), 2));
    end

    ratios = errors(1:end-1) ./ errors(2:end);
    if any(ratios < 3.5)
        error('test_BE2_compute_qbar:OrderFailed', ...
            'qbar extrapolation ratios %s do not show second-order decay.', mat2str(ratios, 8));
    end

    q_bad_prev = q_const;
    q_bad_cur = q_const;
    q_bad_cur(:, :, 1) = 1.0;
    [qbar_bad, ~] = BE2_compute_qbar(q_bad_cur, q_bad_prev);
    formula_bad = 1.5 .* q_bad_cur - 0.5 .* q_bad_prev;
    no_projection_error = norm(qbar_bad(:) - formula_bad(:), inf);
    assert_below(no_projection_error, 0, 'qbar projection policy');

    diag = struct();
    diag.constant_error = const_error;
    diag.qbar_norm = info_const.qbar_norm;
    diag.extrapolation_errors = errors;
    diag.extrapolation_ratios = ratios;
    diag.no_projection_error = no_projection_error;
end

function spatial = smooth_spatial_basis(ops)
    X = ops.X;
    Y = ops.Y;
    spatial = zeros(ops.Ny, ops.Nx, 5);
    spatial(:, :, 1) = 0.020 * sin(X) .* cos(Y);
    spatial(:, :, 2) = 0.016 * cos(2 * X) .* sin(Y);
    spatial(:, :, 3) = 0.014 * sin(X - Y);
    spatial(:, :, 4) = 0.010 * cos(2 * X + Y);
    spatial(:, :, 5) = 0.008 * sin(3 * X - Y);
end

function q = time_field(spatial, t)
    q = zeros(size(spatial));
    for comp = 1:5
        q(:, :, comp) = spatial(:, :, comp) .* exp(0.2 * comp * t) ...
            + 0.003 * comp * sin(0.7 * t) ...
            + 0.002 * comp * cos(0.4 * comp * t);
    end
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_compute_qbar:Failed', '%s error %.16e > %.16e', name, value, tol);
    end
end
