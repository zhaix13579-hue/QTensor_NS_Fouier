function diag = test_BE2_residual_Q_second_order_smoke()
%TEST_BE2_RESIDUAL_Q_SECOND_ORDER_SMOKE Smoke tests for Q-only residual.
    ops = BE2_periodic_operators(8, 8, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 2.0e-3, 'c', 1.1, ...
        'c02', 2.0, 'c21', 0.2, 'c22', 0.1, 'c24', 0.05));
    opts = BE2_default_options(struct('epsilon_projection', 2e-2, ...
        'closure_diagnostics', true, 'radau_nq', 3));

    q_cur = smooth_q(ops, 0.0);
    q_prev = smooth_q(ops, 0.2);
    q_new = smooth_q(ops, -0.1);
    v_cur = smooth_v(ops, 0.1);
    v_prev = smooth_v(ops, 0.3);
    v_tilde_new = smooth_v(ops, -0.2);

    ctx = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_cur, v_prev, ops, params, opts);
    qbar_before = ctx.qbar_raw;
    [RQ, terms] = BE2_residual_Q_second_order_periodic(q_new, v_tilde_new, q_cur, ctx, ops, params, opts);
    qbar_after_error = norm(ctx.qbar_raw(:) - qbar_before(:), inf);

    if ~isequal(size(RQ), [ops.Ny, ops.Nx, 5]) || any(~isfinite(RQ(:)))
        error('test_BE2_residual_Q_second_order_smoke:ResidualFailed', ...
            'RQ has wrong size or NaN/Inf.');
    end
    assert_below(qbar_after_error, 0, 'ctx qbar mutation');
    if ~isfield(ctx, 'proj_info') || ~isfield(ctx.proj_info, 'projection_count')
        error('test_BE2_residual_Q_second_order_smoke:MissingProjectionDiagnostics', ...
            'projection diagnostics are not available from ctx.');
    end

    v_zero = zeros(ops.Ny, ops.Nx, 3);
    ctx_zero = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_zero, v_zero, ops, params, opts);
    [~, terms_zero] = BE2_residual_Q_second_order_periodic(q_new, v_zero, q_cur, ctx_zero, ops, params, opts);
    zero_velocity_term = max([norm(terms_zero.adv_new(:), inf), ...
        norm(terms_zero.adv_cur(:), inf), norm(terms_zero.KN_new(:), inf), norm(terms_zero.KN_cur(:), inf)]);
    assert_below(zero_velocity_term, 5e-13, 'zero velocity transport/coupling terms');

    [I_same, ~] = BE2_Iplus_radau_periodic(q_cur, q_cur, ops, params, opts);
    mu_plus_cur = BE2_mu_plus(q_cur, ops, params, opts);
    Iplus_degenerate_error = relerr(I_same, mu_plus_cur);
    assert_below(Iplus_degenerate_error, 4e-13, 'Iplus degeneration');

    diag = struct();
    diag.residual_norm = norm(RQ(:), 2);
    diag.qbar_after_error = qbar_after_error;
    diag.projection_count = ctx.proj_info.projection_count;
    diag.zero_velocity_term = zero_velocity_term;
    diag.Iplus_degenerate_relative_error = Iplus_degenerate_error;
    diag.left_norm = norm(terms.left(:), 2);
    diag.right_norm = norm(terms.right(:), 2);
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

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_residual_Q_second_order_smoke:Failed', '%s error %.16e > %.16e', name, value, tol);
    end
end
