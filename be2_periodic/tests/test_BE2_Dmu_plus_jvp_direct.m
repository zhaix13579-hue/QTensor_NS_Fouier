function diag = test_BE2_Dmu_plus_jvp_direct()
%TEST_BE2_DMU_PLUS_JVP_DIRECT Direct finite-difference audit of analytic JVP.
%   The center difference is test-only.  Production JVPs remain analytic.
    ops = BE2_periodic_operators(16, 16, 2*pi, 2*pi);
    params = BE2_default_params(struct('c02', 2.0, 'c21', 0.23, 'c22', 0.14, 'c24', 0.05));
    opts = BE2_default_options(struct('debug_c24_zero', false));

    q = smooth_q(ops);
    h = smooth_random_direction(ops);
    eps_fd = 1.0e-6;

    D = BE2_Dmu_plus_jvp(q, h, ops, params, opts);
    fd = (BE2_mu_plus(q + eps_fd .* h, ops, params, opts) ...
        - BE2_mu_plus(q - eps_fd .* h, ops, params, opts)) ./ (2 * eps_fd);

    relative_error = relerr(D, fd);
    absolute_error = norm(D(:) - fd(:), inf);
    assert_below(relative_error, 1.0e-6, 'direct Dmu_plus JVP');

    diag = struct();
    diag.relative_error = relative_error;
    diag.absolute_error = absolute_error;
    diag.fd_epsilon = eps_fd;
    diag.c24 = params.c24;
end

function q = smooth_q(ops)
    X = ops.X;
    Y = ops.Y;
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 0.024 * sin(X + 0.2) .* cos(2 * Y);
    q(:, :, 2) = 0.019 * cos(2 * X - 0.1) .* sin(Y);
    q(:, :, 3) = 0.015 * sin(X - Y + 0.3);
    q(:, :, 4) = 0.012 * cos(2 * X + Y - 0.4);
    q(:, :, 5) = 0.010 * sin(3 * X - 2 * Y + 0.5);
end

function h = smooth_random_direction(ops)
    rng(303);
    X = ops.X;
    Y = ops.Y;
    h = zeros(ops.Ny, ops.Nx, 5);
    modes = [1 0; 0 1; 1 1; 2 -1; -2 1; 3 2];
    for comp = 1:5
        page = zeros(ops.Ny, ops.Nx);
        for m = 1:size(modes, 1)
            kx = modes(m, 1);
            ky = modes(m, 2);
            page = page + 0.002 * randn() * sin(kx * X + ky * Y) ...
                + 0.002 * randn() * cos(kx * X - ky * Y);
        end
        h(:, :, comp) = page;
    end
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_Dmu_plus_jvp_direct:Failed', '%s error %.16e > %.16e', name, value, tol);
    end
end
