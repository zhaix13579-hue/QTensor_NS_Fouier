function diag = test_BE2_Iplus_radau_jvp()
%TEST_BE2_IPLUS_RADAU_JVP Compare analytic Radau JVP with central difference.
%   The finite difference appears only in this test; production JVP routines
%   use BE2_Dmu_plus_jvp analytically.
    ops = BE2_periodic_operators(16, 16, 2*pi, 2*pi);
    params = BE2_default_params(struct('c02', 2.0, 'c21', 0.23, 'c22', 0.15, 'c24', 0.07));
    nqs = [2, 3, 5];
    eps_fd = 1.0e-6;
    errors = zeros(size(nqs));
    abs_errors = zeros(size(nqs));

    q_old = smooth_q(ops, 0.10, 1.0);
    q_new = smooth_q(ops, 0.45, 0.9);
    h = direction_q(ops);

    for k = 1:numel(nqs)
        opts = BE2_default_options(struct('radau_nq', nqs(k), 'debug_c24_zero', false));
        [~, aux] = BE2_Iplus_radau_periodic(q_new, q_old, ops, params, opts);
        DI = BE2_Iplus_radau_periodic_jvp(h, aux, ops, params, opts);

        I_plus = BE2_Iplus_radau_periodic(q_new + eps_fd .* h, q_old, ops, params, opts);
        I_minus = BE2_Iplus_radau_periodic(q_new - eps_fd .* h, q_old, ops, params, opts);
        fd = (I_plus - I_minus) ./ (2 * eps_fd);

        errors(k) = relerr(DI, fd);
        abs_errors(k) = norm(DI(:) - fd(:), inf);
        assert_below(errors(k), 5e-6, sprintf('nq=%d analytic Iplus JVP', nqs(k)));
    end

    diag = struct();
    diag.nq = nqs;
    diag.relative_errors = errors;
    diag.max_relative_error = max(errors);
    diag.max_absolute_error = max(abs_errors);
    diag.fd_epsilon = eps_fd;
end

function q = smooth_q(ops, phase, scale)
    X = ops.X;
    Y = ops.Y;
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = scale * 0.022 * sin(X + phase) .* cos(2 * Y);
    q(:, :, 2) = scale * 0.018 * cos(2 * X - phase) .* sin(Y);
    q(:, :, 3) = scale * 0.014 * sin(X - Y + phase);
    q(:, :, 4) = scale * 0.011 * cos(2 * X + Y - phase);
    q(:, :, 5) = scale * 0.010 * sin(3 * X - 2 * Y + phase);
end

function h = direction_q(ops)
    X = ops.X;
    Y = ops.Y;
    h = zeros(ops.Ny, ops.Nx, 5);
    h(:, :, 1) = 0.009 * cos(X - 0.3) .* cos(Y);
    h(:, :, 2) = 0.007 * sin(2 * X + 0.2) .* cos(Y);
    h(:, :, 3) = 0.006 * cos(X + Y);
    h(:, :, 4) = 0.005 * sin(2 * X - Y);
    h(:, :, 5) = 0.004 * cos(3 * X + Y);
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_Iplus_radau_jvp:Failed', '%s error %.16e > %.16e', name, value, tol);
    end
end
