function diag = test_BE2_residual_terms_no_mutation()
%TEST_BE2_RESIDUAL_TERMS_NO_MUTATION Check inputs and qbar policy are immutable.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-3, 'rho_s', 1.0, ...
        'eta', 0.8, 'c', 0.7, 'zeta', 1.0, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('epsilon_projection', 2e-2, ...
        'closure_diagnostics', true, 'radau_nq', 3, ...
        'return_full_context_terms', true));

    q_cur = inadmissible_constant_q(ops);
    q_prev = q_cur;
    q_new = smooth_q(ops);
    v_cur = smooth_v(ops, 0.1);
    v_prev = smooth_v(ops, 0.3);
    v_tilde_new = smooth_v(ops, -0.2);
    p_cur = 0.03 * sin(ops.X) + 0.02 * cos(ops.Y);
    U_new_vec = BE2_pack_unknown_qv(q_new, v_tilde_new);

    originals = snapshot_inputs(q_cur, q_prev, v_cur, v_prev, p_cur, U_new_vec);
    qbar_expected = BE2_compute_qbar(q_cur, q_prev, opts);

    [~, terms] = BE2_residual_coupled_second_order_periodic( ...
        U_new_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);

    mutation_error = input_mutation_error(originals, q_cur, q_prev, v_cur, v_prev, p_cur, U_new_vec);
    qbar_raw_error = norm(terms.ctx.qbar_raw(:) - qbar_expected(:), inf);
    qbar_proj_change = norm(terms.ctx.qbar_proj(:) - terms.ctx.qbar_raw(:), inf);
    closure_proj_error = norm(terms.ctx.closure.qbar_proj(:) - terms.ctx.qbar_proj(:), inf);

    assert_below(mutation_error, 0, 'input mutation');
    assert_below(qbar_raw_error, 0, 'qbar raw replacement');
    assert_below(closure_proj_error, 0, 'closure projected qbar consistency');
    if terms.projection_count <= 0 || qbar_proj_change <= 1e-8
        error('test_BE2_residual_terms_no_mutation:ProjectionPolicyFailed', ...
            'projection should occur and qbar_raw should remain distinct from qbar_proj.');
    end

    diag = struct();
    diag.input_mutation_inf = mutation_error;
    diag.qbar_raw_error_inf = qbar_raw_error;
    diag.qbar_proj_minus_raw_inf = qbar_proj_change;
    diag.closure_qbar_proj_error_inf = closure_proj_error;
    diag.projection_count = terms.projection_count;
    diag.max_projection_correction = terms.max_projection_correction;
end

function q = inadmissible_constant_q(ops)
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 1.20;
end

function q = smooth_q(ops)
    X = ops.X;
    Y = ops.Y;
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 0.025 + 0.003 * sin(X);
    q(:, :, 2) = 0.010 + 0.002 * cos(Y);
    q(:, :, 3) = 0.004 * sin(X + Y);
    q(:, :, 4) = 0.003 * cos(X - Y);
    q(:, :, 5) = 0.002 * sin(2 * X - Y);
end

function v = smooth_v(ops, phase)
    X = ops.X;
    Y = ops.Y;
    v = zeros(ops.Ny, ops.Nx, 3);
    v(:, :, 1) = 0.06 * sin(X + phase);
    v(:, :, 2) = 0.04 * cos(Y - phase);
    v(:, :, 3) = 0.02 * sin(X - Y + phase);
end

function s = snapshot_inputs(q_cur, q_prev, v_cur, v_prev, p_cur, U_new_vec)
    s = struct('q_cur', q_cur, 'q_prev', q_prev, 'v_cur', v_cur, ...
        'v_prev', v_prev, 'p_cur', p_cur, 'U_new_vec', U_new_vec);
end

function e = input_mutation_error(s, q_cur, q_prev, v_cur, v_prev, p_cur, U_new_vec)
    e = max([norm(q_cur(:) - s.q_cur(:), inf), norm(q_prev(:) - s.q_prev(:), inf), ...
        norm(v_cur(:) - s.v_cur(:), inf), norm(v_prev(:) - s.v_prev(:), inf), ...
        norm(p_cur(:) - s.p_cur(:), inf), norm(U_new_vec(:) - s.U_new_vec(:), inf)]);
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_residual_terms_no_mutation:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
