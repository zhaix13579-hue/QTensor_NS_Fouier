function diag = test_BE2_compute_vbar()
%TEST_BE2_COMPUTE_VBAR Verify second-order velocity extrapolation.
    ops = BE2_periodic_operators(12, 10, 2*pi, 2*pi);

    v_const = zeros(ops.Ny, ops.Nx, 3);
    for comp = 1:3
        v_const(:, :, comp) = 0.2 * comp;
    end
    [vbar_const, info_const] = BE2_compute_vbar(v_const, v_const);
    const_error = norm(vbar_const(:) - v_const(:), inf);
    assert_below(const_error, 5e-16, 'constant vbar');

    dts = [0.2, 0.1, 0.05, 0.025];
    errors = zeros(size(dts));
    t_n = 0.4;
    spatial = smooth_spatial_basis(ops);
    for k = 1:numel(dts)
        dt = dts(k);
        v_cur = time_field(spatial, t_n);
        v_prev = time_field(spatial, t_n - dt);
        v_exact_half = time_field(spatial, t_n + 0.5 * dt);
        vbar = BE2_compute_vbar(v_cur, v_prev);
        errors(k) = norm(vbar(:) - v_exact_half(:), 2) / max(1, norm(v_exact_half(:), 2));
    end
    ratios = errors(1:end-1) ./ errors(2:end);
    if any(ratios < 3.5)
        error('test_BE2_compute_vbar:OrderFailed', ...
            'vbar extrapolation ratios %s do not show second-order decay.', mat2str(ratios, 8));
    end

    v_bad_cur = v_const;
    v_bad_prev = v_const;
    v_bad_cur(:, :, 1) = 99;
    [vbar_bad, ~] = BE2_compute_vbar(v_bad_cur, v_bad_prev);
    formula_bad = 1.5 .* v_bad_cur - 0.5 .* v_bad_prev;
    no_projection_error = norm(vbar_bad(:) - formula_bad(:), inf);
    assert_below(no_projection_error, 0, 'vbar no correction');

    diag = struct();
    diag.constant_error = const_error;
    diag.vbar_norm = info_const.vbar_norm;
    diag.extrapolation_errors = errors;
    diag.extrapolation_ratios = ratios;
    diag.no_projection_error = no_projection_error;
end

function spatial = smooth_spatial_basis(ops)
    X = ops.X;
    Y = ops.Y;
    spatial = zeros(ops.Ny, ops.Nx, 3);
    spatial(:, :, 1) = 0.20 * sin(X) .* cos(Y);
    spatial(:, :, 2) = 0.16 * cos(2 * X) .* sin(Y);
    spatial(:, :, 3) = 0.12 * sin(X - Y);
end

function v = time_field(spatial, t)
    v = zeros(size(spatial));
    for comp = 1:3
        v(:, :, comp) = spatial(:, :, comp) .* exp(0.15 * comp * t) ...
            + 0.04 * comp * sin(0.5 * t);
    end
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_compute_vbar:Failed', '%s error %.16e > %.16e', name, value, tol);
    end
end
