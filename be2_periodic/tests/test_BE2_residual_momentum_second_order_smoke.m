function diag = test_BE2_residual_momentum_second_order_smoke()
%TEST_BE2_RESIDUAL_MOMENTUM_SECOND_ORDER_SMOKE Smoke test for momentum residual.
    ops = BE2_periodic_operators(8, 8, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.2e-3, 'rho_s', 1.3, ...
        'eta', 0.7, 'c', 0.9, 'zeta', 1.1, 'I22', 0.8, 'm0', 1.4, ...
        'c02', 2.0, 'c21', 0.2, 'c22', 0.1, 'c24', 0.05));
    opts = BE2_default_options(struct('epsilon_projection', 2e-2, ...
        'closure_diagnostics', true, 'radau_nq', 3));

    q_cur = smooth_q(ops, 0.0);
    q_prev = smooth_q(ops, 0.2);
    q_new = smooth_q(ops, -0.1);
    v_cur = smooth_v(ops, 0.1);
    v_prev = smooth_v(ops, 0.3);
    v_tilde_new = smooth_v(ops, -0.2);
    p_cur = smooth_p(ops);

    ctx = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_cur, v_prev, ops, params, opts);
    qbar_before = ctx.qbar_raw;
    [Rv, terms] = BE2_residual_momentum_second_order_periodic( ...
        v_tilde_new, q_new, p_cur, v_cur, q_cur, ctx, ops, params, opts);
    qbar_after_error = norm(ctx.qbar_raw(:) - qbar_before(:), inf);

    if ~isequal(size(Rv), [ops.Ny, ops.Nx, 3]) || any(~isfinite(Rv(:)))
        error('test_BE2_residual_momentum_second_order_smoke:ResidualFailed', ...
            'Rv has wrong size or NaN/Inf.');
    end
    assert_below(qbar_after_error, 0, 'ctx qbar mutation');

    required_terms = {'adv_new', 'adv_cur', 'gradp', 'visc_new', 'visc_cur', ...
        'Iplus', 'divN_Iplus', 'divN_mu_minus', 'divKM4_new', 'divKM4_cur', ...
        'gradQ_Iplus', 'gradQ_mu_minus', 'left', 'right'};
    for k = 1:numel(required_terms)
        if ~isfield(terms, required_terms{k})
            error('test_BE2_residual_momentum_second_order_smoke:MissingTerm', ...
                'terms.%s is missing.', required_terms{k});
        end
    end

    if ~isfield(ctx, 'proj_info') || ~isfield(ctx.proj_info, 'projection_count')
        error('test_BE2_residual_momentum_second_order_smoke:MissingProjectionDiagnostics', ...
            'projection diagnostics are not available from ctx.');
    end

    diag = struct();
    diag.residual_norm = norm(Rv(:), 2);
    diag.qbar_after_error = qbar_after_error;
    diag.projection_count = ctx.proj_info.projection_count;
    diag.left_norm = norm(terms.left(:), 2);
    diag.right_norm = norm(terms.right(:), 2);
    diag.divN_Iplus_norm = norm(terms.divN_Iplus(:), 2);
    diag.divKM4_new_norm = norm(terms.divKM4_new(:), 2);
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

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_residual_momentum_second_order_smoke:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
