function diag = test_BE2_newton_smoke_solve_full_continuous_forced()
%TEST_BE2_NEWTON_SMOKE_SOLVE_FULL_CONTINUOUS_FORCED Round 30 solve smoke.
    [ops, params, opts] = setup_case();
    state0 = BE2_make_full_forced_exact_history(0.0, params.dt, ops, params, opts);
    forcing_mid = BE2_continuous_forcing_full_be2_terms(0.5 * params.dt, ...
        ops, params, opts);
    U0 = exact_unknown(params.dt, ops, params, opts) + 1.0e-7 .* deterministic_direction(ops);
    [U_sol, solve_info] = BE2_newton_smoke_solve_full_continuous_forced( ...
        U0, state0.q_cur, state0.q_prev, state0.v_cur, state0.v_prev, ...
        state0.p_cur, forcing_mid, ops, params, opts);
    R_final = BE2_residual_coupled_full_continuous_forced_experiment( ...
        U_sol, state0.q_cur, state0.q_prev, state0.v_cur, state0.v_prev, ...
        state0.p_cur, forcing_mid, ops, params, opts);
    [q_sol, ~] = BE2_unpack_unknown_qv(U_sol, ops);
    q_margin = BE2_q_margin_diagnostics(q_sol, opts);
    if ~solve_info.used_analytic_jvp || solve_info.final_residual_norm >= ...
            solve_info.initial_residual_norm || norm(R_final(:), 2) > 1.0e-11
        error('test_BE2_newton_smoke_solve_full_continuous_forced:BadSolve', ...
            'full continuous forced Newton smoke solve did not reduce residual enough.');
    end
    if ~q_margin.is_admissible || q_margin.min_distance_to_lower < 0.25
        error('test_BE2_newton_smoke_solve_full_continuous_forced:BadQ', ...
            'solution q is not safely admissible.');
    end

    diag = struct();
    diag.initial_residual_norm = solve_info.initial_residual_norm;
    diag.final_residual_norm = solve_info.final_residual_norm;
    diag.residual_reduction_ratio = solve_info.residual_reduction_ratio;
    diag.iterations = solve_info.iterations;
    diag.reason = solve_info.reason;
    diag.used_analytic_jvp = solve_info.used_analytic_jvp;
    diag.q_distance_to_lower = q_margin.min_distance_to_lower;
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
    q = zeros(ops.Ny, ops.Nx, 5);
    v = zeros(ops.Ny, ops.Nx, 3);
    q(:, :, 1) = sin(ops.X + 0.2) .* sin(ops.Y - 0.1);
    q(:, :, 2) = 0.7 .* cos(ops.X - 0.3) .* sin(ops.Y + 0.4);
    q(:, :, 3) = 0.5 .* sin(ops.X + ops.Y);
    q(:, :, 4) = 0.4 .* cos(ops.X - ops.Y);
    q(:, :, 5) = 0.3 .* sin(2 .* ops.X - ops.Y);
    v(:, :, 1) = sin(ops.X) .* cos(ops.Y);
    v(:, :, 2) = 0.8 .* cos(ops.X) .* sin(ops.Y);
    v(:, :, 3) = 0.6 .* sin(ops.X + ops.Y);
    dU = BE2_pack_unknown_qv(q, v);
    dU = dU ./ max(1, norm(dU(:), 2));
end

function [ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-3, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('manufactured_q_amplitude', 1.0e-3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'gmres_tol', 1.0e-11, 'gmres_maxit', 60, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-13));
end
