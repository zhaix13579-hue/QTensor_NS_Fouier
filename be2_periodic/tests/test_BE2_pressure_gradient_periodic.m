function diag = test_BE2_pressure_gradient_periodic()
%TEST_BE2_PRESSURE_GRADIENT_PERIODIC Tests pressure gradient local term.
    ops = BE2_periodic_operators(16, 16, 2*pi, 2*pi);

    p_const = 2.3 * ones(ops.Ny, ops.Nx);
    grad_const = BE2_pressure_gradient_periodic(p_const, ops);
    const_error = norm(grad_const(:), inf);
    assert_below(const_error, 2e-13, 'constant pressure gradient');

    X = ops.X;
    Y = ops.Y;
    p = sin(2 * X) + 0.3 * cos(3 * Y);
    gradp = BE2_pressure_gradient_periodic(p, ops);

    expected = zeros(ops.Ny, ops.Nx, 3);
    expected(:, :, 1) = 2 * cos(2 * X);
    expected(:, :, 2) = -0.9 * sin(3 * Y);
    gradient_error = relerr(gradp, expected);
    third_error = norm(gradp(:, :, 3), inf);

    assert_below(gradient_error, 3e-13, 'analytic pressure gradient');
    assert_below(third_error, 0, 'third pressure-gradient component');

    diag = struct();
    diag.constant_gradient_inf = const_error;
    diag.analytic_relative_error = gradient_error;
    diag.third_component_inf = third_error;
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_pressure_gradient_periodic:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
