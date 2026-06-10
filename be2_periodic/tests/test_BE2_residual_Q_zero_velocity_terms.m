function diag = test_BE2_residual_Q_zero_velocity_terms()
%TEST_BE2_RESIDUAL_Q_ZERO_VELOCITY_TERMS Check Q residual algebra with v=0.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.5e-3, 'c', 0.9, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('epsilon_projection', 2e-2, ...
        'closure_diagnostics', true, 'radau_nq', 3));

    q_cur = smooth_q(ops, 0.0);
    q_prev = smooth_q(ops, 0.2);
    q_new = smooth_q(ops, -0.15);
    v_zero = zeros(ops.Ny, ops.Nx, 3);

    ctx = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_zero, v_zero, ops, params, opts);
    [RQ, terms] = BE2_residual_Q_second_order_periodic(q_new, v_zero, q_cur, ctx, ops, params, opts);

    [Iplus, ~] = BE2_Iplus_radau_periodic(q_new, q_cur, ops, params, opts);
    manual = q_new ...
        + params.dt .* BE2_apply_block5(ctx.closure.M, Iplus) ...
        - q_cur ...
        - params.dt .* BE2_apply_block5(ctx.closure.M, ctx.mu_minus_bar);

    algebra_error = relerr(RQ, manual);
    assert_below(algebra_error, 3e-14, 'zero-velocity residual algebra');

    zero_terms = max([norm(terms.adv_new(:), inf), norm(terms.adv_cur(:), inf), ...
        norm(terms.KN_new(:), inf), norm(terms.KN_cur(:), inf)]);
    assert_below(zero_terms, 5e-13, 'zero velocity terms');

    diag = struct();
    diag.algebra_relative_error = algebra_error;
    diag.zero_velocity_terms_inf = zero_terms;
    diag.residual_norm = norm(RQ(:), 2);
    diag.manual_norm = norm(manual(:), 2);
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

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_residual_Q_zero_velocity_terms:Failed', '%s error %.16e > %.16e', name, value, tol);
    end
end
