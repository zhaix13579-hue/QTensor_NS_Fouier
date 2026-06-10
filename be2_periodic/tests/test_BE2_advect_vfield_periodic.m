function diag = test_BE2_advect_vfield_periodic()
%TEST_BE2_ADVECT_VFIELD_PERIODIC Tests velocity advection local term.
    ops = BE2_periodic_operators(16, 16, 2*pi, 2*pi);
    v_target = trig_vfield(ops);

    v_const_target = repmat(reshape([0.2, -0.1, 0.3], 1, 1, 3), ops.Ny, ops.Nx, 1);
    v_adv = trig_advecting_v(ops);
    adv_const = BE2_advect_vfield_periodic(v_adv, v_const_target, ops);
    const_error = norm(adv_const(:), inf);
    assert_below(const_error, 2e-13, 'constant target advection');

    vx_expected = analytic_vx(ops);
    vy_expected = analytic_vy(ops);

    v_x = zeros(ops.Ny, ops.Nx, 3);
    v_x(:, :, 1) = 1;
    adv_x = BE2_advect_vfield_periodic(v_x, v_target, ops);
    x_error = relerr(adv_x, vx_expected);
    assert_below(x_error, 3e-13, 'x advection');

    v_y = zeros(ops.Ny, ops.Nx, 3);
    v_y(:, :, 2) = 1;
    adv_y = BE2_advect_vfield_periodic(v_y, v_target, ops);
    y_error = relerr(adv_y, vy_expected);
    assert_below(y_error, 3e-13, 'y advection');

    adv_general = BE2_advect_vfield_periodic(v_adv, v_target, ops);
    manual = zeros(ops.Ny, ops.Nx, 3);
    for comp = 1:3
        manual(:, :, comp) = v_adv(:, :, 1) .* vx_expected(:, :, comp) ...
            + v_adv(:, :, 2) .* vy_expected(:, :, comp);
    end
    trig_error = relerr(adv_general, manual);
    assert_below(trig_error, 5e-13, 'trigonometric advection');

    diag = struct();
    diag.constant_target_inf = const_error;
    diag.x_advection_relative_error = x_error;
    diag.y_advection_relative_error = y_error;
    diag.trigonometric_relative_error = trig_error;
end

function v = trig_vfield(ops)
    X = ops.X;
    Y = ops.Y;
    v = zeros(ops.Ny, ops.Nx, 3);
    v(:, :, 1) = sin(2 * X) + 0.4 * cos(Y);
    v(:, :, 2) = cos(X - Y);
    v(:, :, 3) = sin(X + 2 * Y);
end

function v_adv = trig_advecting_v(ops)
    X = ops.X;
    Y = ops.Y;
    v_adv = zeros(ops.Ny, ops.Nx, 3);
    v_adv(:, :, 1) = 0.7 + 0.1 * sin(Y);
    v_adv(:, :, 2) = -0.2 + 0.1 * cos(X);
    v_adv(:, :, 3) = 2.0 * sin(X + Y);
end

function vx = analytic_vx(ops)
    X = ops.X;
    Y = ops.Y;
    vx = zeros(ops.Ny, ops.Nx, 3);
    vx(:, :, 1) = 2 * cos(2 * X);
    vx(:, :, 2) = -sin(X - Y);
    vx(:, :, 3) = cos(X + 2 * Y);
end

function vy = analytic_vy(ops)
    X = ops.X;
    Y = ops.Y;
    vy = zeros(ops.Ny, ops.Nx, 3);
    vy(:, :, 1) = -0.4 * sin(Y);
    vy(:, :, 2) = sin(X - Y);
    vy(:, :, 3) = 2 * cos(X + 2 * Y);
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_advect_vfield_periodic:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
