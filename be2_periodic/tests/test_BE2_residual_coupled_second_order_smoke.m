function diag = test_BE2_residual_coupled_second_order_smoke()
%TEST_BE2_RESIDUAL_COUPLED_SECOND_ORDER_SMOKE Smoke test for coupled residual.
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

    originals = snapshot_inputs(q_cur, q_prev, v_cur, v_prev, p_cur, U_new_vec);
    [R, terms] = BE2_residual_coupled_second_order_periodic( ...
        U_new_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
    mutation_error = input_mutation_error(originals, q_cur, q_prev, v_cur, v_prev, p_cur, U_new_vec);

    expected_length = 8 * ops.Nx * ops.Ny;
    if ~isvector(R) || numel(R) ~= expected_length || any(~isfinite(R(:)))
        error('test_BE2_residual_coupled_second_order_smoke:ResidualFailed', ...
            'R has wrong length or NaN/Inf.');
    end
    if ~isfinite(terms.RQ_norm) || ~isfinite(terms.Rv_norm) || ~isfinite(terms.R_norm)
        error('test_BE2_residual_coupled_second_order_smoke:InvalidNorms', ...
            'terms residual norms must be finite.');
    end
    if ~isfield(terms, 'projection_count') || ~isfield(terms, 'max_projection_correction')
        error('test_BE2_residual_coupled_second_order_smoke:MissingProjectionTerms', ...
            'projection diagnostics are missing.');
    end
    assert_below(mutation_error, 0, 'input mutation');

    diag = struct();
    diag.residual_norm = terms.R_norm;
    diag.RQ_norm = terms.RQ_norm;
    diag.Rv_norm = terms.Rv_norm;
    diag.projection_count = terms.projection_count;
    diag.max_projection_correction = terms.max_projection_correction;
    diag.input_mutation_inf = mutation_error;
    diag.vector_length = numel(R);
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

function s = snapshot_inputs(q_cur, q_prev, v_cur, v_prev, p_cur, U_new_vec)
    s = struct('q_cur', q_cur, 'q_prev', q_prev, 'v_cur', v_cur, ...
        'v_prev', v_prev, 'p_cur', p_cur, 'U_new_vec', U_new_vec);
end

function e = input_mutation_error(s, q_cur, q_prev, v_cur, v_prev, p_cur, U_new_vec)
    e = max([norm(q_cur(:) - s.q_cur(:), inf), norm(q_prev(:) - s.q_prev(:), inf), ...
        norm(v_cur(:) - s.v_cur(:), inf), norm(v_prev(:) - s.v_prev(:), inf), ...
        norm(p_cur(:) - s.p_cur(:), inf), norm(U_new_vec(:) - s.U_new_vec(:), inf)]);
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
        error('test_BE2_residual_coupled_second_order_smoke:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
