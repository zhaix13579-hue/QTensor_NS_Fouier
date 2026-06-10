function diag = test_BE2_newton_smoke_projection_stress()
%TEST_BE2_NEWTON_SMOKE_PROJECTION_STRESS Bounded loop on projection fixture.
    s = load(fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_residual_projection_stress_case_v1.mat'), 'case_data');
    case_data = s.case_data;
    ops = BE2_periodic_operators(case_data.Nx, case_data.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(case_data.opts_relevant);
    opts.gmres_tol = 1.0e-6;
    opts.gmres_maxit = 30;
    opts.newton_smoke_max_iter = 3;
    opts.newton_smoke_res_tol = 1.0e-10;

    ctx_before = BE2_make_Q_residual_context_periodic( ...
        case_data.q_cur, case_data.q_prev, case_data.v_cur, case_data.v_prev, ...
        ops, case_data.params, opts);
    qbar_raw_before = ctx_before.qbar_raw;

    [U_sol, solve_info] = BE2_newton_smoke_solve( ...
        case_data.U_new_vec, case_data.q_cur, case_data.q_prev, ...
        case_data.v_cur, case_data.v_prev, case_data.p_cur, ops, case_data.params, opts);
    ctx_after = BE2_make_Q_residual_context_periodic( ...
        case_data.q_cur, case_data.q_prev, case_data.v_cur, case_data.v_prev, ...
        ops, case_data.params, opts);
    qbar_raw_error = norm(ctx_after.qbar_raw(:) - qbar_raw_before(:), inf);

    [q_sol, ~] = BE2_unpack_unknown_qv(U_sol, ops);
    [q_ok, q_info] = BE2_is_qfield_admissible(q_sol, opts);

    if ctx_before.proj_info.projection_count <= 0
        error('test_BE2_newton_smoke_projection_stress:NoProjection', ...
            'projection-stress fixture should trigger qbar projection.');
    end
    if solve_info.iterations < 1
        error('test_BE2_newton_smoke_projection_stress:NoAcceptedProposal', ...
            'smoke loop should accept at least one proposal.');
    end
    if solve_info.final_residual_norm >= solve_info.initial_residual_norm
        error('test_BE2_newton_smoke_projection_stress:NoDecrease', ...
            'projection-stress residual did not decrease.');
    end
    if any(diff(solve_info.residual_norms) > 1.0e-10)
        error('test_BE2_newton_smoke_projection_stress:NonMonotone', ...
            'projection-stress residual norms are not monotone.');
    end
    if ~q_ok
        error('test_BE2_newton_smoke_projection_stress:InadmissibleQ', ...
            'projection-stress final q is inadmissible.');
    end
    assert_below(qbar_raw_error, 0, 'qbar raw mutation');
    if norm(ctx_before.qbar_proj(:) - ctx_before.qbar_raw(:), inf) <= 1.0e-8
        error('test_BE2_newton_smoke_projection_stress:ProjectionPolicyFailed', ...
            'qbar projection should affect closure input.');
    end
    if solve_info.converged && ~strcmp(solve_info.reason, 'residual_tolerance')
        error('test_BE2_newton_smoke_projection_stress:BadConvergenceReason', ...
            'converged stress run has inconsistent reason.');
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
    diag.gmres_flags = solve_info.gmres_flags;
    diag.gmres_relres = solve_info.gmres_relres;
    diag.projection_count = ctx_before.proj_info.projection_count;
    diag.max_projection_correction = ctx_before.proj_info.max_correction_inf;
    diag.qbar_raw_mutation_inf = qbar_raw_error;
    diag.qbar_proj_minus_raw_inf = norm(ctx_before.qbar_proj(:) - ctx_before.qbar_raw(:), inf);
    diag.q_min_lambda = q_info.min_lambda;
    diag.q_max_lambda = q_info.max_lambda;
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_newton_smoke_projection_stress:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
