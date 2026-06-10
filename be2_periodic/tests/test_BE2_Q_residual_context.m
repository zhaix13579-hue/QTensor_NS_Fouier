function diag = test_BE2_Q_residual_context()
%TEST_BE2_Q_RESIDUAL_CONTEXT Verify frozen data policy for Q residual.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('c02', 2.0, 'c21', 0.2, 'c22', 0.1, 'c24', 0.05));
    opts = BE2_default_options(struct('epsilon_projection', 2e-2, ...
        'closure_diagnostics', true, 'use_projected_qbar_everywhere', false));

    q_cur = smooth_q(ops, 0.0);
    q_prev = smooth_q(ops, 0.2);
    v_cur = smooth_v(ops, 0.1);
    v_prev = smooth_v(ops, 0.3);

    ctx = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_cur, v_prev, ops, params, opts);

    qbar_formula = 1.5 .* q_cur - 0.5 .* q_prev;
    vbar_formula = 1.5 .* v_cur - 0.5 .* v_prev;
    qbar_error = norm(ctx.qbar_raw(:) - qbar_formula(:), inf);
    vbar_error = norm(ctx.vbar(:) - vbar_formula(:), inf);
    assert_below(qbar_error, 5e-16, 'qbar raw');
    assert_below(vbar_error, 5e-16, 'vbar');

    [qx, qy] = BE2_periodic_derivatives(ctx.qbar_raw, ops);
    grad_error = max(relerr(ctx.grad_qbar.dx, qx), relerr(ctx.grad_qbar.dy, qy));
    assert_below(grad_error, 2e-14, 'raw qbar gradient');

    mu_ref = BE2_mu_minus(ctx.qbar_raw, ops, params, opts);
    mu_error = relerr(ctx.mu_minus_bar, mu_ref);
    assert_below(mu_error, 2e-14, 'raw qbar mu_minus');

    if ~isfield(ctx.closure, 'N') || ~isfield(ctx.closure, 'M') || ~isfield(ctx, 'proj_info')
        error('test_BE2_Q_residual_context:MissingFields', 'context missing closure/projection fields.');
    end
    proj_link_error = norm(ctx.qbar_proj(:) - ctx.closure.qbar_proj(:), inf);
    assert_below(proj_link_error, 0, 'qbar_proj link');

    diag = struct();
    diag.qbar_error = qbar_error;
    diag.vbar_error = vbar_error;
    diag.grad_relative_error = grad_error;
    diag.mu_minus_relative_error = mu_error;
    diag.projection_count = ctx.proj_info.projection_count;
    diag.qbar_proj_minus_raw_norm = ctx.context_info.qbar_proj_minus_raw_norm;
end

function q = smooth_q(ops, phase)
    X = ops.X;
    Y = ops.Y;
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 0.030 + 0.003 * sin(X + phase);
    q(:, :, 2) = 0.012 + 0.002 * cos(Y - phase);
    q(:, :, 3) = 0.004 * sin(X + Y + phase);
    q(:, :, 4) = 0.003 * cos(X - Y + phase);
    q(:, :, 5) = 0.002 * sin(2 * X - Y + phase);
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
        error('test_BE2_Q_residual_context:Failed', '%s error %.16e > %.16e', name, value, tol);
    end
end
