function diag = test_BE2_residual_momentum_zero_terms()
%TEST_BE2_RESIDUAL_MOMENTUM_ZERO_TERMS Checks momentum residual degeneracies.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-3, 'rho_s', 1.2, ...
        'eta', 0.8, 'c', 0.7, 'zeta', 1.1, 'I22', 0.9, 'm0', 1.3, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('epsilon_projection', 2e-2, ...
        'closure_diagnostics', true, 'radau_nq', 3));

    q_cur = smooth_q(ops, 0.0);
    q_prev = smooth_q(ops, 0.2);
    q_new = smooth_q(ops, -0.1);
    v_zero = zeros(ops.Ny, ops.Nx, 3);
    p_zero = zeros(ops.Ny, ops.Nx);

    ctx = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_zero, v_zero, ops, params, opts);
    [~, terms] = BE2_residual_momentum_second_order_periodic( ...
        v_zero, q_new, p_zero, v_zero, q_cur, ctx, ops, params, opts);

    zero_velocity_terms = max([ ...
        norm(terms.adv_new(:), inf), norm(terms.adv_cur(:), inf), ...
        norm(terms.visc_new(:), inf), norm(terms.visc_cur(:), inf), ...
        norm(terms.gradp(:), inf), norm(terms.divKM4_new(:), inf), ...
        norm(terms.divKM4_cur(:), inf)]);
    assert_below(zero_velocity_terms, 5e-13, ...
        'zero velocity advection/viscous/pressure/kappaM4 terms');

    q_const = repmat(reshape([0.02, 0.01, 0.003, -0.002, 0.001], 1, 1, 5), ops.Ny, ops.Nx, 1);
    ctx_const = BE2_make_Q_residual_context_periodic(q_const, q_const, v_zero, v_zero, ops, params, opts);
    [Rv_const, terms_const] = BE2_residual_momentum_second_order_periodic( ...
        v_zero, q_const, p_zero, v_zero, q_const, ctx_const, ops, params, opts);

    gradQ_terms = max([norm(terms_const.gradQ_Iplus(:), inf), ...
        norm(terms_const.gradQ_mu_minus(:), inf)]);
    divN_terms = max([norm(terms_const.divN_Iplus(:), inf), ...
        norm(terms_const.divN_mu_minus(:), inf)]);
    residual_const_norm = norm(Rv_const(:), inf);

    assert_below(gradQ_terms, 5e-12, 'constant q gradQ terms');
    assert_below(divN_terms, 5e-10, 'constant q divN terms');
    assert_below(residual_const_norm, 5e-10, 'constant q zero-velocity residual');

    manual = terms.left - terms.right;
    algebra_error = relerr(manual, ...
        BE2_residual_momentum_second_order_periodic(v_zero, q_new, p_zero, v_zero, q_cur, ctx, ops, params, opts));
    assert_below(algebra_error, 3e-14, 'terms algebra');

    diag = struct();
    diag.zero_velocity_terms_inf = zero_velocity_terms;
    diag.constant_q_gradQ_terms_inf = gradQ_terms;
    diag.constant_q_divN_terms_inf = divN_terms;
    diag.constant_q_residual_inf = residual_const_norm;
    diag.terms_algebra_relative_error = algebra_error;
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
        error('test_BE2_residual_momentum_zero_terms:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
