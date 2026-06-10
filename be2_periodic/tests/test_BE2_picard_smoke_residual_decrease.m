function diag = test_BE2_picard_smoke_residual_decrease()
%TEST_BE2_PICARD_SMOKE_RESIDUAL_DECREASE Verifies smoke Picard decreases residual.
    [ops, params, opts, fields] = smoke_case();
    U0 = BE2_initial_guess_second_order(fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, ops, params, opts);

    [U_sol, solve_info] = BE2_picard_smoke_solve( ...
        U0, fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, fields.p_cur, ...
        ops, params, opts);
    [q_sol, ~] = BE2_unpack_unknown_qv(U_sol, ops);
    [q_ok, q_info] = BE2_is_qfield_admissible(q_sol, opts);

    if any(~isfinite(U_sol(:))) || any(~isfinite(solve_info.residual_norms(:)))
        error('test_BE2_picard_smoke_residual_decrease:NonFinite', ...
            'solver output contains NaN/Inf.');
    end
    if solve_info.final_residual_norm >= solve_info.initial_residual_norm
        error('test_BE2_picard_smoke_residual_decrease:NoDecrease', ...
            'final residual %.16e >= initial %.16e.', ...
            solve_info.final_residual_norm, solve_info.initial_residual_norm);
    end
    if ~q_ok
        error('test_BE2_picard_smoke_residual_decrease:InadmissibleQ', ...
            'Picard q solution is inadmissible.');
    end

    diag = struct();
    diag.converged = solve_info.converged;
    diag.iterations = solve_info.iterations;
    diag.initial_residual_norm = solve_info.initial_residual_norm;
    diag.final_residual_norm = solve_info.final_residual_norm;
    diag.residual_reduction_ratio = solve_info.final_residual_norm / solve_info.initial_residual_norm;
    diag.min_alpha = min(solve_info.alpha_history);
    diag.q_min_lambda = q_info.min_lambda;
    diag.q_max_lambda = q_info.max_lambda;
    diag.reason = solve_info.reason;
end

function [ops, params, opts, fields] = smoke_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.2, ...
        'eta', 0.8, 'c', 0.7, 'zeta', 1.0, 'I22', 0.9, 'm0', 1.3, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2e-2, ...
        'closure_diagnostics', true, 'picard_max_iter', 8, ...
        'picard_omega_q', 0.05, 'picard_omega_v', 0.05, ...
        'picard_res_tol', 1e-10, 'admissibility_margin', 1e-10));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
end
