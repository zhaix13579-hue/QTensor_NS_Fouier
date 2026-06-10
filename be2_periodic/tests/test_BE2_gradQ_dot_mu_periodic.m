function diag = test_BE2_gradQ_dot_mu_periodic()
%TEST_BE2_GRADQ_DOT_MU_PERIODIC Tests weighted grad(Q) · mu local term.
    ops = BE2_periodic_operators(16, 16, 2*pi, 2*pi);

    q_const = repmat(reshape([0.03, 0.01, 0.002, -0.001, 0.003], 1, 1, 5), ops.Ny, ops.Nx, 1);
    mu = smooth_mu(ops);
    g_const_q = BE2_gradQ_dot_mu_periodic(q_const, mu, ops, struct(), struct());
    const_q_error = norm(g_const_q(:), inf);
    assert_below(const_q_error, 2e-13, 'constant q');

    q = smooth_q(ops);
    mu_zero = zeros(ops.Ny, ops.Nx, 5);
    g_zero_mu = BE2_gradQ_dot_mu_periodic(q, mu_zero, ops, struct(), struct());
    zero_mu_error = norm(g_zero_mu(:), inf);
    assert_below(zero_mu_error, 2e-13, 'zero mu');

    X = ops.X;
    Y = ops.Y;
    q_simple = zeros(ops.Ny, ops.Nx, 5);
    q_simple(:, :, 1) = sin(X) + cos(2 * Y);
    mu_simple = zeros(ops.Ny, ops.Nx, 5);
    mu_simple(:, :, 1) = 3;
    g_simple = BE2_gradQ_dot_mu_periodic(q_simple, mu_simple, ops, struct(), struct());
    expected = zeros(ops.Ny, ops.Nx, 3);
    expected(:, :, 1) = 2 * cos(X);
    expected(:, :, 2) = -4 * sin(2 * Y);
    simple_error = relerr(g_simple, expected);
    assert_below(simple_error, 4e-13, 'simple weighted gradQ dot mu');

    g_real = BE2_gradQ_dot_mu_periodic(q, mu, ops, struct(), struct());
    if ~isequal(size(g_real), [ops.Ny, ops.Nx, 3]) || any(~isfinite(g_real(:)))
        error('test_BE2_gradQ_dot_mu_periodic:RealFieldFailed', ...
            'smooth field result has wrong size or NaN/Inf.');
    end
    third_error = norm(g_real(:, :, 3), inf);
    assert_below(third_error, 0, 'third component');

    diag = struct();
    diag.constant_q_inf = const_q_error;
    diag.zero_mu_inf = zero_mu_error;
    diag.simple_weighted_relative_error = simple_error;
    diag.third_component_inf = third_error;
    diag.real_field_norm = norm(g_real(:), 2);
end

function q = smooth_q(ops)
    X = ops.X;
    Y = ops.Y;
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 0.020 + 0.003 * sin(X);
    q(:, :, 2) = 0.010 + 0.002 * cos(Y);
    q(:, :, 3) = 0.004 * sin(X + Y);
    q(:, :, 4) = 0.003 * cos(X - Y);
    q(:, :, 5) = 0.002 * sin(2 * X - Y);
end

function mu = smooth_mu(ops)
    X = ops.X;
    Y = ops.Y;
    mu = zeros(ops.Ny, ops.Nx, 5);
    mu(:, :, 1) = 0.1 * sin(X);
    mu(:, :, 2) = 0.2 * cos(Y);
    mu(:, :, 3) = 0.05 * sin(X + Y);
    mu(:, :, 4) = 0.04 * cos(X - Y);
    mu(:, :, 5) = 0.03 * sin(2 * X - Y);
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_gradQ_dot_mu_periodic:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
