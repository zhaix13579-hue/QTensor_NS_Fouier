function diag = test_BE2_residual_coupled_zero_velocity_case()
%TEST_BE2_RESIDUAL_COUPLED_ZERO_VELOCITY_CASE Check zero-velocity degeneracy.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = default_params();
    opts = default_opts();

    q_cur = smooth_q(ops, 0.0);
    q_prev = smooth_q(ops, 0.2);
    q_new = smooth_q(ops, -0.1);
    v_zero = zeros(ops.Ny, ops.Nx, 3);
    p_zero = zeros(ops.Ny, ops.Nx);
    U_new_vec = BE2_pack_unknown_qv(q_new, v_zero);

    [R, terms] = BE2_residual_coupled_second_order_periodic( ...
        U_new_vec, q_cur, q_prev, v_zero, v_zero, p_zero, ops, params, opts);
    if any(~isfinite(R(:)))
        error('test_BE2_residual_coupled_zero_velocity_case:NonFinite', ...
            'coupled residual contains NaN/Inf.');
    end

    Q_zero_terms = max([norm(terms.Q.adv_new(:), inf), norm(terms.Q.adv_cur(:), inf), ...
        norm(terms.Q.KN_new(:), inf), norm(terms.Q.KN_cur(:), inf)]);
    V_zero_terms = max([norm(terms.V.adv_new(:), inf), norm(terms.V.adv_cur(:), inf), ...
        norm(terms.V.gradp(:), inf), norm(terms.V.visc_new(:), inf), ...
        norm(terms.V.visc_cur(:), inf), norm(terms.V.divKM4_new(:), inf), ...
        norm(terms.V.divKM4_cur(:), inf)]);
    assert_below(Q_zero_terms, 5e-13, 'Q zero velocity terms');
    assert_below(V_zero_terms, 5e-13, 'V zero velocity terms');

    manual_RQ = terms.Q.left - terms.Q.right;
    manual_Rv = terms.V.left - terms.V.right;
    manual_R = BE2_pack_unknown_qv(manual_RQ, manual_Rv);
    manual_error = relerr(R, manual_R);
    assert_below(manual_error, 3e-14, 'manual packed residual');

    diag = struct();
    diag.Q_zero_velocity_terms_inf = Q_zero_terms;
    diag.V_zero_velocity_terms_inf = V_zero_terms;
    diag.manual_packed_relative_error = manual_error;
    diag.residual_norm = norm(R(:), 2);
end

function params = default_params()
    params = BE2_default_params(struct('dt', 1.0e-3, 'rho_s', 1.2, ...
        'eta', 0.8, 'c', 0.7, 'zeta', 1.1, 'I22', 0.9, 'm0', 1.3, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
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

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_residual_coupled_zero_velocity_case:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
