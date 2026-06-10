function diag = test_BE2_kappa_from_v_periodic()
%TEST_BE2_KAPPA_FROM_V_PERIODIC Verify velocity-gradient tensor convention.
    ops = BE2_periodic_operators(32, 32, 2*pi, 2*pi);

    v_const = ones(ops.Ny, ops.Nx, 3);
    kappa_const = BE2_kappa_from_v_periodic(v_const, ops);
    const_error = norm(kappa_const(:), inf);
    assert_below(const_error, 5e-13, 'constant velocity kappa');

    v = smooth_v(ops);
    [vx, vy] = BE2_periodic_derivatives(v, ops);
    kappa = BE2_kappa_from_v_periodic(v, ops);

    row_errors = zeros(1, 3);
    for comp = 1:3
        row_errors(comp) = max( ...
            relerr(kappa(:, :, comp, 1), vx(:, :, comp)), ...
            relerr(kappa(:, :, comp, 2), vy(:, :, comp)));
    end
    third_column_error = norm(reshape(kappa(:, :, :, 3), [], 1), inf);

    assert_below(max(row_errors), 2e-14, 'kappa first two columns');
    assert_below(third_column_error, 0, 'kappa third column');

    diag = struct();
    diag.constant_error = const_error;
    diag.row_relative_errors = row_errors;
    diag.third_column_error = third_column_error;
    diag.v3_dx_norm = norm(reshape(kappa(:, :, 3, 1), [], 1), 2);
    diag.v3_dy_norm = norm(reshape(kappa(:, :, 3, 2), [], 1), 2);
end

function v = smooth_v(ops)
    X = ops.X;
    Y = ops.Y;
    v = zeros(ops.Ny, ops.Nx, 3);
    v(:, :, 1) = sin(X) .* cos(2 * Y);
    v(:, :, 2) = cos(2 * X - Y);
    v(:, :, 3) = sin(3 * X + 2 * Y);
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_kappa_from_v_periodic:Failed', '%s error %.16e > %.16e', name, value, tol);
    end
end
