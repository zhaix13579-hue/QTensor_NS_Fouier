function diag = test_BE2_continuous_forced_jvp_operator_experiment()
%TEST_BE2_CONTINUOUS_FORCED_JVP_OPERATOR_EXPERIMENT Operator consistency.
    [ops, params, opts] = setup_case();
    state = exact_initial_state(params.dt, ops, params, opts);
    forcing_mid = BE2_continuous_forcing_simplified_model(0.5 * params.dt, ops, params, opts);
    U_base = BE2_initial_guess_second_order(state.q_cur, state.q_prev, ...
        state.v_cur, state.v_prev, ops, params, opts);
    op = BE2_make_continuous_forced_jvp_operator_experiment( ...
        U_base, state.q_cur, state.q_prev, state.v_cur, state.v_prev, ...
        state.p_cur, forcing_mid, ops, params, opts);
    R_direct = BE2_residual_coupled_continuous_forced_experiment( ...
        U_base, state.q_cur, state.q_prev, state.v_cur, state.v_prev, ...
        state.p_cur, forcing_mid, ops, params, opts);
    R_inf = norm(op.R_base(:) - R_direct(:), inf);
    dU = deterministic_direction(ops);
    J = op.apply(dU);
    epsv = 1.0e-7;
    Rp = BE2_residual_coupled_continuous_forced_experiment( ...
        U_base + epsv*dU, state.q_cur, state.q_prev, state.v_cur, state.v_prev, ...
        state.p_cur, forcing_mid, ops, params, opts);
    Rm = BE2_residual_coupled_continuous_forced_experiment( ...
        U_base - epsv*dU, state.q_cur, state.q_prev, state.v_cur, state.v_prev, ...
        state.p_cur, forcing_mid, ops, params, opts);
    J_ref = (Rp - Rm) ./ (2 * epsv);
    J_rel = norm(J(:) - J_ref(:), 2) / max(1, norm(J_ref(:), 2));
    if R_inf > 1.0e-14 || J_rel > 1.0e-8 || ~op.used_analytic_jvp
        error('test_BE2_continuous_forced_jvp_operator_experiment:BadOperator', ...
            'continuous forced JVP operator is inconsistent.');
    end

    diag = struct();
    diag.R_base_inf = R_inf;
    diag.J_relative_error = J_rel;
    diag.R_base_norm = op.R_base_norm;
    diag.used_analytic_jvp = op.used_analytic_jvp;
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

function state = exact_initial_state(dt, ops, params, opts)
    ex_prev = BE2_manufactured_qv_solution(-dt, ops, params, opts);
    ex_cur = BE2_manufactured_qv_solution(0, ops, params, opts);
    state = struct('q_prev', ex_prev.q, 'q_cur', ex_cur.q, ...
        'v_prev', ex_prev.v, 'v_cur', ex_cur.v, 'p_cur', ex_cur.p);
end

function [ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-3, 'rho_s', 1.1, 'eta', 0.6));
    opts = BE2_default_options(struct('continuous_forced_model', 'velocity_pressure_only'));
end

