function diag = test_BE2_Iplus_radau()
%TEST_BE2_IPLUS_RADAU Verify periodic Radau I_plus assembly.
%   q fields use the Round 01 Fourier layout Ny-by-Nx-by-5.
    ops = BE2_periodic_operators(16, 16, 2*pi, 2*pi);
    params = BE2_default_params(struct('c02', 2.0, 'c21', 0.27, 'c22', 0.13, 'c24', 0.09));
    opts = BE2_default_options(struct('radau_nq', 5, 'debug_c24_zero', false));

    q_old = smooth_q(ops, 0.0);
    [I_same, aux_same] = BE2_Iplus_radau_periodic(q_old, q_old, ops, params, opts);
    mu_old = BE2_mu_plus(q_old, ops, params, opts);
    same_state_error = relerr(I_same, mu_old);
    assert_below(same_state_error, 4e-13, 'Iplus(q,q)=mu_plus(q)');

    [s_ref, w_ref] = BE2_radau01_rule(opts.radau_nq);
    node_error = norm(aux_same.s(:) - s_ref(:), inf);
    weight_error = norm(aux_same.w(:) - w_ref(:), inf);
    endpoint_error = abs(aux_same.s(end) - 1);
    stage_error = 0;
    for r = 1:numel(s_ref)
        stage_error = max(stage_error, norm(reshape(aux_same.q_stages(:, :, :, r) - q_old, [], 1), inf));
    end
    assert_below(node_error, 0, 'Radau nodes');
    assert_below(weight_error, 0, 'Radau weights');
    assert_below(endpoint_error, 0, 'Radau endpoint');
    assert_below(stage_error, 3e-16, 'same-state stages');

    q_new = smooth_q(ops, 0.37);
    opts_linear = opts;
    opts_linear.radau_nq = 3;
    opts_linear.mu_plus_handle = @linear_mu_plus;
    [I_linear, aux_linear] = BE2_Iplus_radau_periodic(q_new, q_old, ops, params, opts_linear);
    exact_linear = linear_mu_plus(0.5 .* (q_new + q_old), ops, params, opts_linear);
    linear_error = relerr(I_linear, exact_linear);
    assert_below(linear_error, 2e-14, 'linear test mu_plus integral');

    [s_linear, w_linear] = BE2_radau01_rule(opts_linear.radau_nq);
    stage_linear_error = 0;
    for r = 1:numel(s_linear)
        exact_stage = s_linear(r) .* q_new + (1 - s_linear(r)) .* q_old;
        stage_linear_error = max(stage_linear_error, norm(reshape(aux_linear.q_stages(:, :, :, r) - exact_stage, [], 1), inf));
    end
    linear_node_error = norm(aux_linear.s(:) - s_linear(:), inf);
    linear_weight_error = norm(aux_linear.w(:) - w_linear(:), inf);
    assert_below(stage_linear_error, 3e-16, 'linear stages');
    assert_below(linear_node_error, 0, 'linear nodes');
    assert_below(linear_weight_error, 0, 'linear weights');

    diag = struct();
    diag.same_state_relative_error = same_state_error;
    diag.node_error = node_error;
    diag.weight_error = weight_error;
    diag.stage_error = stage_error;
    diag.linear_relative_error = linear_error;
    diag.linear_stage_error = stage_linear_error;
    diag.radau_nodes_nq5 = aux_same.s(:).';
    diag.radau_weights_nq5 = aux_same.w(:).';
end

function y = linear_mu_plus(q, ~, ~, ~)
    y = 1.7 .* q - 0.13;
end

function q = smooth_q(ops, phase)
    X = ops.X;
    Y = ops.Y;
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 0.026 * sin(X + phase) .* cos(Y);
    q(:, :, 2) = 0.020 * cos(2 * X - phase) .* sin(Y);
    q(:, :, 3) = 0.015 * sin(X + 2 * Y + phase);
    q(:, :, 4) = 0.012 * cos(2 * X - Y + phase);
    q(:, :, 5) = 0.010 * sin(3 * X + Y - phase);
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_Iplus_radau:Failed', '%s error %.16e > %.16e', name, value, tol);
    end
end
