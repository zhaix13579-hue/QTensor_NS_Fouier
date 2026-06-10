function diag = test_BE2_newton_smoke_solve_convergence()
%TEST_BE2_NEWTON_SMOKE_SOLVE_CONVERGENCE Smooth small-step smoke loop.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'gmres_tol', 1.0e-7, 'gmres_maxit', 30, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-10));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
    U0 = BE2_initial_guess_second_order( ...
        fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, ops, params, opts);

    [U_sol, solve_info] = BE2_newton_smoke_solve( ...
        U0, fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, ...
        fields.p_cur, ops, params, opts);
    [q_sol, ~] = BE2_unpack_unknown_qv(U_sol, ops);
    [q_ok, q_info] = BE2_is_qfield_admissible(q_sol, opts);

    if any(~isfinite(U_sol(:))) || any(~isfinite(solve_info.residual_norms(:)))
        error('test_BE2_newton_smoke_solve_convergence:NonFinite', ...
            'Newton smoke output contains NaN/Inf.');
    end
    if any(diff(solve_info.residual_norms) > 1.0e-12)
        error('test_BE2_newton_smoke_solve_convergence:NonMonotone', ...
            'residual norms are not monotone nonincreasing.');
    end
    if solve_info.final_residual_norm >= solve_info.initial_residual_norm
        error('test_BE2_newton_smoke_solve_convergence:NoDecrease', ...
            'final residual did not decrease.');
    end
    if solve_info.residual_reduction_ratio >= 1.0e-6
        error('test_BE2_newton_smoke_solve_convergence:WeakDecrease', ...
            'residual reduction ratio %.16e is too large.', solve_info.residual_reduction_ratio);
    end
    if ~q_ok
        error('test_BE2_newton_smoke_solve_convergence:InadmissibleQ', ...
            'final q field is inadmissible.');
    end
    if any(solve_info.gmres_relres >= 1) || any(solve_info.gmres_flags ~= 0)
        error('test_BE2_newton_smoke_solve_convergence:BadGMRES', ...
            'GMRES did not reduce the linear residual on every attempt.');
    end
    if ~solve_info.used_analytic_jvp
        error('test_BE2_newton_smoke_solve_convergence:NotAnalyticJVP', ...
            'smoke solver must report analytic JVP usage.');
    end

    diag = struct();
    diag.converged = solve_info.converged;
    diag.iterations = solve_info.iterations;
    diag.reason = solve_info.reason;
    diag.initial_residual_norm = solve_info.initial_residual_norm;
    diag.final_residual_norm = solve_info.final_residual_norm;
    diag.residual_reduction_ratio = solve_info.residual_reduction_ratio;
    diag.residual_norms = solve_info.residual_norms;
    diag.alpha_history = solve_info.alpha_history;
    diag.gmres_relres = solve_info.gmres_relres;
    diag.q_min_lambda = q_info.min_lambda;
    diag.q_max_lambda = q_info.max_lambda;
end
