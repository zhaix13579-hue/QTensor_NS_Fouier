function diag = test_BE2_advect_qfield_periodic()
%TEST_BE2_ADVECT_QFIELD_PERIODIC Verify periodic q advection.
    ops = BE2_periodic_operators(32, 32, 2*pi, 2*pi);
    q = smooth_q(ops);
    q_const = ones(ops.Ny, ops.Nx, 5);

    v = zeros(ops.Ny, ops.Nx, 3);
    v(:, :, 1) = 0.7;
    v(:, :, 2) = -0.4;
    const_adv = BE2_advect_qfield_periodic(v, q_const, ops);
    const_error = norm(const_adv(:), inf);
    assert_below(const_error, 5e-13, 'constant q advection');

    [qx, qy] = BE2_periodic_derivatives(q, ops);

    vx = zeros(ops.Ny, ops.Nx, 3);
    vx(:, :, 1) = 1;
    adv_x = BE2_advect_qfield_periodic(vx, q, ops);
    dx_error = relerr(adv_x, qx);
    assert_below(dx_error, 2e-14, 'unit x advection');

    vy = zeros(ops.Ny, ops.Nx, 3);
    vy(:, :, 2) = 1;
    adv_y = BE2_advect_qfield_periodic(vy, q, ops);
    dy_error = relerr(adv_y, qy);
    assert_below(dy_error, 2e-14, 'unit y advection');

    v_mix = zeros(ops.Ny, ops.Nx, 3);
    v_mix(:, :, 1) = 0.3;
    v_mix(:, :, 2) = -0.2;
    v_mix(:, :, 3) = 99;
    adv_mix = BE2_advect_qfield_periodic(v_mix, q, ops);
    exact_mix = 0.3 .* qx - 0.2 .* qy;
    mix_error = relerr(adv_mix, exact_mix);
    assert_below(mix_error, 2e-14, 'mixed advection');

    diag = struct();
    diag.constant_error = const_error;
    diag.dx_relative_error = dx_error;
    diag.dy_relative_error = dy_error;
    diag.mixed_relative_error = mix_error;
end

function q = smooth_q(ops)
    X = ops.X;
    Y = ops.Y;
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = sin(X) .* cos(2 * Y);
    q(:, :, 2) = cos(2 * X - Y);
    q(:, :, 3) = sin(3 * X + Y);
    q(:, :, 4) = cos(X - 3 * Y);
    q(:, :, 5) = sin(2 * X - 2 * Y);
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_advect_qfield_periodic:Failed', '%s error %.16e > %.16e', name, value, tol);
    end
end
