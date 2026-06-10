function diag = test_BE2_div_sym_kappa_periodic()
%TEST_BE2_DIV_SYM_KAPPA_PERIODIC Tests div(kappa+kappa^T).
    ops = BE2_periodic_operators(16, 16, 2*pi, 2*pi);

    v_const = repmat(reshape([0.1, -0.2, 0.05], 1, 1, 3), ops.Ny, ops.Nx, 1);
    div_const = BE2_div_sym_kappa_periodic(v_const, ops);
    const_error = norm(div_const(:), inf);
    assert_below(const_error, 2e-13, 'constant velocity div sym kappa');

    v = trig_vfield(ops);
    div_sym = BE2_div_sym_kappa_periodic(v, ops);
    expected = analytic_div_sym(ops);
    analytic_error = relerr(div_sym, expected);
    third_error = relerr(div_sym(:, :, 3), expected(:, :, 3));

    assert_below(analytic_error, 5e-13, 'analytic div sym kappa');
    assert_below(third_error, 5e-13, 'third component laplacian');

    diag = struct();
    diag.constant_inf = const_error;
    diag.analytic_relative_error = analytic_error;
    diag.third_laplacian_relative_error = third_error;
end

function v = trig_vfield(ops)
    X = ops.X;
    Y = ops.Y;
    v = zeros(ops.Ny, ops.Nx, 3);
    v(:, :, 1) = sin(2 * X) + 0.5 * cos(Y);
    v(:, :, 2) = cos(X - Y);
    v(:, :, 3) = sin(X + 2 * Y);
end

function expected = analytic_div_sym(ops)
    X = ops.X;
    Y = ops.Y;
    expected = zeros(ops.Ny, ops.Nx, 3);
    expected(:, :, 1) = -8 * sin(2 * X) - 0.5 * cos(Y) + cos(X - Y);
    expected(:, :, 2) = -3 * cos(X - Y);
    expected(:, :, 3) = -5 * sin(X + 2 * Y);
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_div_sym_kappa_periodic:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
