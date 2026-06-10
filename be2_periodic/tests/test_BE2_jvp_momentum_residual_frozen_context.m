function diag = test_BE2_jvp_momentum_residual_frozen_context()
%TEST_BE2_JVP_MOMENTUM_RESIDUAL_FROZEN_CONTEXT Tests momentum residual JVP.
    [ops, params, opts, q_cur, q_prev, q_new, v_cur, v_prev, v_new, p_cur] = local_case();
    ctx = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_cur, v_prev, ops, params, opts);
    dq = smooth_direction_q(ops);
    dv = smooth_direction_v(ops);
    zq = zeros(size(dq));
    zv = zeros(size(dv));
    eps_fd = 1.0e-6;

    err_dq = audit(zq + dq, zv, q_new, v_new, p_cur, v_cur, q_cur, ctx, ops, params, opts, eps_fd);
    err_dv = audit(zq, dv, q_new, v_new, p_cur, v_cur, q_cur, ctx, ops, params, opts, eps_fd);
    err_mix = audit(dq, dv, q_new, v_new, p_cur, v_cur, q_cur, ctx, ops, params, opts, eps_fd);

    assert_below(max([err_dq, err_dv, err_mix]), 5e-6, 'momentum residual JVP');

    diag = struct();
    diag.only_dq_relative_error = err_dq;
    diag.only_dv_relative_error = err_dv;
    diag.mixed_relative_error = err_mix;
    diag.fd_epsilon = eps_fd;
end

function err = audit(dq, dv, q_new, v_new, p_cur, v_cur, q_cur, ctx, ops, params, opts, eps_fd)
    JRv = BE2_jvp_residual_momentum_second_order_periodic( ...
        v_new, q_new, dv, dq, q_cur, ctx, ops, params, opts);
    Rp = BE2_residual_momentum_second_order_periodic( ...
        v_new + eps_fd .* dv, q_new + eps_fd .* dq, p_cur, v_cur, q_cur, ctx, ops, params, opts);
    Rm = BE2_residual_momentum_second_order_periodic( ...
        v_new - eps_fd .* dv, q_new - eps_fd .* dq, p_cur, v_cur, q_cur, ctx, ops, params, opts);
    fd = (Rp - Rm) ./ (2 * eps_fd);
    err = relerr(JRv, fd);
end

function [ops, params, opts, q_cur, q_prev, q_new, v_cur, v_prev, v_new, p_cur] = local_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 8e-5, 'rho_s', 1.15, ...
        'eta', 0.75, 'c', 0.85, 'zeta', 1.05, 'I22', 0.9, 'm0', 1.25, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.12, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2e-2, ...
        'closure_diagnostics', true, 'debug_c24_zero', false));
    fields = BE2_make_deterministic_fields(ops, params, opts, 17);
    q_cur = fields.q_cur; q_prev = fields.q_prev; q_new = fields.q_new;
    v_cur = fields.v_cur; v_prev = fields.v_prev; v_new = fields.v_tilde_new;
    p_cur = fields.p_cur;
end

function dq = smooth_direction_q(ops)
    dq = zeros(ops.Ny, ops.Nx, 5);
    dq(:, :, 1) = 0.2 * sin(ops.X + 0.3);
    dq(:, :, 2) = 0.1 * cos(ops.Y - 0.1);
    dq(:, :, 3) = 0.08 * sin(ops.X + ops.Y);
    dq(:, :, 4) = 0.06 * cos(ops.X - ops.Y);
    dq(:, :, 5) = 0.05 * sin(2 * ops.X - ops.Y);
end

function dv = smooth_direction_v(ops)
    dv = zeros(ops.Ny, ops.Nx, 3);
    dv(:, :, 1) = 0.2 * cos(ops.X);
    dv(:, :, 2) = 0.15 * sin(ops.Y + 0.2);
    dv(:, :, 3) = 0.1 * cos(ops.X - ops.Y);
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_jvp_momentum_residual_frozen_context:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
