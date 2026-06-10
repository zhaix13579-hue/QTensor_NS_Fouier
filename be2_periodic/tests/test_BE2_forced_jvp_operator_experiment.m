function diag = test_BE2_forced_jvp_operator_experiment()
%TEST_BE2_FORCED_JVP_OPERATOR_EXPERIMENT Analytic JVP operator checks.
    [ops, params, opts] = setup_case();
    forcing = BE2_evaluate_manufactured_forcing(1.0e-3, params.dt, ops, params, opts);
    U_base = forcing.U_exact + 1.0e-7 * deterministic_direction(ops);
    op = BE2_make_forced_jvp_operator_experiment( ...
        U_base, forcing.q_cur_exact, forcing.q_prev_exact, ...
        forcing.v_cur_exact, forcing.v_prev_exact, forcing.p_cur_exact, ...
        forcing, ops, params, opts);
    R_direct = BE2_residual_coupled_forced_experiment( ...
        U_base, forcing.q_cur_exact, forcing.q_prev_exact, ...
        forcing.v_cur_exact, forcing.v_prev_exact, forcing.p_cur_exact, ...
        forcing, ops, params, opts);
    R_inf = norm(op.R_base(:) - R_direct(:), inf);
    dU = deterministic_direction(ops);
    J_forced = op.apply(dU);
    J_base = BE2_jvp_residual_coupled_second_order_periodic( ...
        U_base, dU, forcing.q_cur_exact, forcing.q_prev_exact, ...
        forcing.v_cur_exact, forcing.v_prev_exact, forcing.p_cur_exact, ...
        ops, params, opts);
    J_inf = norm(J_forced(:) - J_base(:), inf);
    exact_op = BE2_make_forced_jvp_operator_experiment( ...
        forcing.U_exact, forcing.q_cur_exact, forcing.q_prev_exact, ...
        forcing.v_cur_exact, forcing.v_prev_exact, forcing.p_cur_exact, ...
        forcing, ops, params, opts);
    if R_inf > 1.0e-14 || J_inf > 1.0e-14 || exact_op.R_base_norm > 1.0e-12
        error('test_BE2_forced_jvp_operator_experiment:BadOperator', ...
            'forced JVP operator does not match forced residual/original JVP.');
    end
    if ~isfield(op, 'used_analytic_jvp') || ~op.used_analytic_jvp
        error('test_BE2_forced_jvp_operator_experiment:NotAnalytic', ...
            'forced operator must mark analytic JVP usage.');
    end

    diag = struct();
    diag.R_base_inf = R_inf;
    diag.J_apply_inf = J_inf;
    diag.exact_R_base_norm = exact_op.R_base_norm;
    diag.perturbed_R_base_norm = op.R_base_norm;
end

function dU = deterministic_direction(ops)
    dq = zeros(ops.Ny, ops.Nx, 5);
    dv = zeros(ops.Ny, ops.Nx, 3);
    dq(:, :, 1) = sin(ops.X + 0.1) .* sin(ops.Y - 0.2);
    dq(:, :, 2) = 0.7 * cos(ops.X - 0.3) .* sin(ops.Y + 0.4);
    dq(:, :, 3) = 0.5 * sin(ops.X + ops.Y);
    dq(:, :, 4) = 0.4 * cos(ops.X - ops.Y);
    dq(:, :, 5) = 0.3 * sin(2 * ops.X - ops.Y);
    dv(:, :, 1) = sin(ops.X) .* cos(ops.Y);
    dv(:, :, 2) = 0.8 * cos(ops.X) .* sin(ops.Y);
    dv(:, :, 3) = 0.6 * sin(ops.X + ops.Y);
    dU = BE2_pack_unknown_qv(dq, dv);
    dU = dU / max(1, norm(dU(:), 2));
end

function [ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 5.0e-4, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true));
end

