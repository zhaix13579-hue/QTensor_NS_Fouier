function diag = test_BE2_newton_proposal_projection_stress()
%TEST_BE2_NEWTON_PROPOSAL_PROJECTION_STRESS Tests proposal with qbar projection.
    s = load(fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_residual_projection_stress_case_v1.mat'), 'case_data');
    case_data = s.case_data;
    ops = BE2_periodic_operators(case_data.Nx, case_data.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(case_data.opts_relevant);
    opts.gmres_tol = 1.0e-6;
    opts.gmres_maxit = 30;
    opts.newton_max_line_search = 50;
    opts.newton_min_alpha = 1.0e-12;
    opts.newton_armijo_c = 1.0e-4;

    ctx_before = BE2_make_Q_residual_context_periodic( ...
        case_data.q_cur, case_data.q_prev, case_data.v_cur, case_data.v_prev, ...
        ops, case_data.params, opts);
    qbar_raw_before = ctx_before.qbar_raw;

    [U_trial, proposal_info] = BE2_newton_proposal_once( ...
        case_data.U_new_vec, case_data.q_cur, case_data.q_prev, ...
        case_data.v_cur, case_data.v_prev, case_data.p_cur, ops, case_data.params, opts);
    ctx_after = BE2_make_Q_residual_context_periodic( ...
        case_data.q_cur, case_data.q_prev, case_data.v_cur, case_data.v_prev, ...
        ops, case_data.params, opts);
    qbar_raw_error = norm(ctx_after.qbar_raw(:) - qbar_raw_before(:), inf);

    [q_trial, ~] = BE2_unpack_unknown_qv(U_trial, ops);
    [q_ok, q_info] = BE2_is_qfield_admissible(q_trial, opts);

    if ctx_before.proj_info.projection_count <= 0
        error('test_BE2_newton_proposal_projection_stress:NoProjection', ...
            'projection-stress fixture should trigger qbar projection.');
    end
    assert_below(qbar_raw_error, 0, 'qbar raw mutation');
    if norm(ctx_before.qbar_proj(:) - ctx_before.qbar_raw(:), inf) <= 1.0e-8
        error('test_BE2_newton_proposal_projection_stress:ProjectionPolicyFailed', ...
            'qbar projection should affect closure input in stress fixture.');
    end
    if ~q_ok
        error('test_BE2_newton_proposal_projection_stress:InadmissibleReturnedQ', ...
            'returned q field is inadmissible.');
    end
    if proposal_info.accepted
        if proposal_info.trial_residual_norm >= proposal_info.base_residual_norm
            error('test_BE2_newton_proposal_projection_stress:NoResidualDecrease', ...
                'accepted stress proposal did not decrease residual.');
        end
    else
        if strcmp(proposal_info.ls_info.reason, 'accepted') || ...
                norm(U_trial(:) - case_data.U_new_vec(:), inf) > 0
            error('test_BE2_newton_proposal_projection_stress:BadRejection', ...
                'rejected proposal must return U_base with a non-accepted reason.');
        end
    end
    if any(~isfinite(U_trial(:))) || ~isfinite(proposal_info.base_residual_norm)
        error('test_BE2_newton_proposal_projection_stress:NonFinite', ...
            'projection-stress proposal output contains NaN/Inf.');
    end

    diag = struct();
    diag.accepted = proposal_info.accepted;
    diag.reason = proposal_info.ls_info.reason;
    diag.alpha = proposal_info.alpha;
    diag.num_backtracks = proposal_info.ls_info.num_backtracks;
    diag.base_residual_norm = proposal_info.base_residual_norm;
    diag.trial_residual_norm = proposal_info.trial_residual_norm;
    diag.residual_reduction_ratio = proposal_info.residual_reduction_ratio;
    diag.projection_count = ctx_before.proj_info.projection_count;
    diag.max_projection_correction = ctx_before.proj_info.max_correction_inf;
    diag.qbar_raw_mutation_inf = qbar_raw_error;
    diag.qbar_proj_minus_raw_inf = norm(ctx_before.qbar_proj(:) - ctx_before.qbar_raw(:), inf);
    diag.q_min_lambda = q_info.min_lambda;
    diag.q_max_lambda = q_info.max_lambda;
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_newton_proposal_projection_stress:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
