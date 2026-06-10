function diag = test_BE2_jvp_Iplus_periodic()
%TEST_BE2_JVP_IPLUS_PERIODIC Tests analytic Iplus JVP wrapper.
    ops = BE2_periodic_operators(6, 6, 2*pi, 2*pi);
    params = BE2_default_params(struct('c24', 0.05, 'c02', 2.0, ...
        'c21', 0.18, 'c22', 0.12));
    opts0 = BE2_default_options(struct('debug_c24_zero', false));
    q_cur = smooth_q(ops, 0.1);
    q_new = smooth_q(ops, -0.2);
    dq = smooth_direction_q(ops);
    eps_fd = 1.0e-6;

    nq_values = [2, 3, 5];
    wrapper_errors = zeros(size(nq_values));
    fd_errors = zeros(size(nq_values));
    for k = 1:numel(nq_values)
        opts = opts0;
        opts.radau_nq = nq_values(k);
        [~, aux] = BE2_Iplus_radau_periodic(q_new, q_cur, ops, params, opts);
        direct = BE2_Iplus_radau_periodic_jvp(dq, aux, ops, params, opts);
        wrapped = BE2_jvp_Iplus_periodic(q_new, q_cur, dq, ops, params, opts);
        wrapper_errors(k) = relerr(wrapped, direct);

        Iplus_p = BE2_Iplus_radau_periodic(q_new + eps_fd .* dq, q_cur, ops, params, opts);
        Iplus_m = BE2_Iplus_radau_periodic(q_new - eps_fd .* dq, q_cur, ops, params, opts);
        fd = (Iplus_p - Iplus_m) ./ (2 * eps_fd);
        fd_errors(k) = relerr(wrapped, fd);
    end

    assert_below(max(wrapper_errors), 0, 'wrapper/direct Iplus JVP');
    assert_below(max(fd_errors), 2e-6, 'Iplus JVP finite-difference audit');

    diag = struct();
    diag.nq = nq_values;
    diag.wrapper_relative_errors = wrapper_errors;
    diag.fd_relative_errors = fd_errors;
    diag.max_wrapper_relative_error = max(wrapper_errors);
    diag.max_fd_relative_error = max(fd_errors);
    diag.fd_epsilon = eps_fd;
end

function q = smooth_q(ops, phase)
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 0.025 + 0.003 * sin(ops.X + phase);
    q(:, :, 2) = 0.010 + 0.002 * cos(ops.Y - phase);
    q(:, :, 3) = 0.004 * sin(ops.X + ops.Y + phase);
    q(:, :, 4) = 0.003 * cos(ops.X - ops.Y + phase);
    q(:, :, 5) = 0.002 * sin(2 * ops.X - ops.Y + phase);
end

function dq = smooth_direction_q(ops)
    dq = zeros(ops.Ny, ops.Nx, 5);
    dq(:, :, 1) = 0.2 * sin(ops.X + 0.3);
    dq(:, :, 2) = 0.1 * cos(ops.Y - 0.1);
    dq(:, :, 3) = 0.08 * sin(ops.X + ops.Y);
    dq(:, :, 4) = 0.06 * cos(ops.X - ops.Y);
    dq(:, :, 5) = 0.05 * sin(2 * ops.X - ops.Y);
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_jvp_Iplus_periodic:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
