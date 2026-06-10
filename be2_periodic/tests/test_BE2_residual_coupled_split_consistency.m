function diag = test_BE2_residual_coupled_split_consistency()
%TEST_BE2_RESIDUAL_COUPLED_SPLIT_CONSISTENCY Compare coupled and direct splits.
    ops = BE2_periodic_operators(8, 8, 2*pi, 2*pi);
    params = default_params();
    opts = default_opts();

    q_cur = smooth_q(ops, 0.0);
    q_prev = smooth_q(ops, 0.2);
    q_new = smooth_q(ops, -0.1);
    v_cur = smooth_v(ops, 0.1);
    v_prev = smooth_v(ops, 0.3);
    v_tilde_new = smooth_v(ops, -0.2);
    p_cur = smooth_p(ops);
    U_new_vec = BE2_pack_unknown_qv(q_new, v_tilde_new);

    ctx = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_cur, v_prev, ops, params, opts);
    [RQ_direct, ~] = BE2_residual_Q_second_order_periodic( ...
        q_new, v_tilde_new, q_cur, ctx, ops, params, opts);
    [Rv_direct, ~] = BE2_residual_momentum_second_order_periodic( ...
        v_tilde_new, q_new, p_cur, v_cur, q_cur, ctx, ops, params, opts);

    [R_coupled, terms] = BE2_residual_coupled_second_order_periodic( ...
        U_new_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
    [RQ_from_coupled, Rv_from_coupled] = BE2_unpack_unknown_qv(R_coupled, ops);

    RQ_error = relerr(RQ_from_coupled, RQ_direct);
    Rv_error = relerr(Rv_from_coupled, Rv_direct);
    R_error = relerr(R_coupled, BE2_pack_unknown_qv(RQ_direct, Rv_direct));

    assert_below(RQ_error, 5e-13, 'Q split consistency');
    assert_below(Rv_error, 5e-13, 'momentum split consistency');
    assert_below(R_error, 5e-13, 'packed split consistency');

    diag = struct();
    diag.RQ_split_relative_error = RQ_error;
    diag.Rv_split_relative_error = Rv_error;
    diag.packed_split_relative_error = R_error;
    diag.RQ_norm = terms.RQ_norm;
    diag.Rv_norm = terms.Rv_norm;
    diag.R_norm = terms.R_norm;
end

function params = default_params()
    params = BE2_default_params(struct('dt', 1.2e-3, 'rho_s', 1.3, ...
        'eta', 0.7, 'c', 0.9, 'zeta', 1.1, 'I22', 0.8, 'm0', 1.4, ...
        'c02', 2.0, 'c21', 0.2, 'c22', 0.1, 'c24', 0.05));
end

function opts = default_opts()
    opts = BE2_default_options(struct('epsilon_projection', 2e-2, ...
        'closure_diagnostics', true, 'radau_nq', 3, ...
        'return_full_context_terms', true));
end

function q = smooth_q(ops, phase)
    X = ops.X;
    Y = ops.Y;
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 0.030 + 0.004 * sin(X + phase);
    q(:, :, 2) = 0.012 + 0.003 * cos(Y - phase);
    q(:, :, 3) = 0.006 * sin(X + Y + phase);
    q(:, :, 4) = 0.005 * cos(X - Y + phase);
    q(:, :, 5) = 0.004 * sin(2 * X - Y + phase);
end

function v = smooth_v(ops, phase)
    X = ops.X;
    Y = ops.Y;
    v = zeros(ops.Ny, ops.Nx, 3);
    v(:, :, 1) = 0.08 * sin(X + phase);
    v(:, :, 2) = 0.05 * cos(Y - phase);
    v(:, :, 3) = 0.03 * sin(X - Y + phase);
end

function p = smooth_p(ops)
    p = 0.07 * sin(ops.X) + 0.04 * cos(2 * ops.Y);
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_residual_coupled_split_consistency:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
