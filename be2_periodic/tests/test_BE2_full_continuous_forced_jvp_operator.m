function diag = test_BE2_full_continuous_forced_jvp_operator()
%TEST_BE2_FULL_CONTINUOUS_FORCED_JVP_OPERATOR Round 30 full forced op.
    [ops, params, opts] = setup_case();
    state0 = BE2_make_full_forced_exact_history(0.0, params.dt, ops, params, opts);
    forcing_mid = BE2_continuous_forcing_full_be2_terms(0.5 * params.dt, ...
        ops, params, opts);
    U_base = exact_unknown(params.dt, ops, params, opts) + 1.0e-7 .* deterministic_direction(ops);
    op = BE2_make_full_continuous_forced_jvp_operator( ...
        U_base, state0.q_cur, state0.q_prev, state0.v_cur, state0.v_prev, ...
        state0.p_cur, forcing_mid, ops, params, opts);
    R_direct = BE2_residual_coupled_full_continuous_forced_experiment( ...
        U_base, state0.q_cur, state0.q_prev, state0.v_cur, state0.v_prev, ...
        state0.p_cur, forcing_mid, ops, params, opts);
    R_inf = norm(op.R_base(:) - R_direct(:), inf);
    dU = deterministic_direction(ops);
    J_op = op.apply(dU);
    J_direct = BE2_jvp_residual_coupled_second_order_periodic( ...
        U_base, dU, state0.q_cur, state0.q_prev, state0.v_cur, state0.v_prev, ...
        state0.p_cur, ops, params, opts);
    J_direct_rel = norm(J_op(:) - J_direct(:), 2) / max(1, norm(J_direct(:), 2));

    epsv = 1.0e-7;
    Rp = BE2_residual_coupled_full_continuous_forced_experiment( ...
        U_base + epsv .* dU, state0.q_cur, state0.q_prev, state0.v_cur, ...
        state0.v_prev, state0.p_cur, forcing_mid, ops, params, opts);
    Rm = BE2_residual_coupled_full_continuous_forced_experiment( ...
        U_base - epsv .* dU, state0.q_cur, state0.q_prev, state0.v_cur, ...
        state0.v_prev, state0.p_cur, forcing_mid, ops, params, opts);
    J_ref = (Rp - Rm) ./ (2 * epsv);
    J_audit_rel = norm(J_op(:) - J_ref(:), 2) / max(1, norm(J_ref(:), 2));

    if R_inf > 1.0e-14 || J_direct_rel > 1.0e-14 || ...
            J_audit_rel > 1.0e-8 || ~op.used_analytic_jvp
        error('test_BE2_full_continuous_forced_jvp_operator:BadOperator', ...
            'full continuous forced JVP operator is inconsistent.');
    end

    diag = struct();
    diag.R_base_inf = R_inf;
    diag.J_direct_relative_error = J_direct_rel;
    diag.J_audit_relative_error = J_audit_rel;
    diag.R_base_norm = op.R_base_norm;
    diag.used_analytic_jvp = op.used_analytic_jvp;
end

function U = exact_unknown(t_new, ops, params, opts)
    exact_new = BE2_manufactured_qv_solution(t_new, ops, params, opts);
    exact_cur = BE2_manufactured_qv_solution(t_new - params.dt, ops, params, opts);
    dp = exact_new.p - exact_cur.p;
    [dpx, dpy] = BE2_periodic_gradient(dp, ops);
    vtilde = exact_new.v;
    vtilde(:, :, 1) = vtilde(:, :, 1) + params.dt / (2 * params.rho_s) * dpx;
    vtilde(:, :, 2) = vtilde(:, :, 2) + params.dt / (2 * params.rho_s) * dpy;
    U = BE2_pack_unknown_qv(exact_new.q, vtilde);
end

function dU = deterministic_direction(ops)
    dq = zeros(ops.Ny, ops.Nx, 5);
    dv = zeros(ops.Ny, ops.Nx, 3);
    dq(:, :, 1) = sin(ops.X + 0.11) .* sin(ops.Y - 0.13);
    dq(:, :, 2) = 0.7 .* cos(ops.X - 0.17) .* sin(ops.Y + 0.19);
    dq(:, :, 3) = 0.5 .* sin(ops.X + ops.Y + 0.23);
    dq(:, :, 4) = 0.4 .* cos(ops.X - ops.Y - 0.29);
    dq(:, :, 5) = 0.3 .* sin(2 .* ops.X - ops.Y + 0.31);
    dv(:, :, 1) = sin(ops.X + 0.37) .* cos(ops.Y - 0.41);
    dv(:, :, 2) = 0.8 .* cos(ops.X - 0.43) .* sin(ops.Y + 0.47);
    dv(:, :, 3) = 0.6 .* sin(ops.X + ops.Y - 0.53);
    dU = BE2_pack_unknown_qv(dq, dv);
    dU = dU ./ max(1, norm(dU(:), 2));
end

function [ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-3, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('manufactured_q_amplitude', 1.0e-3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true));
end
