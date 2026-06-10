function diag = test_BE2_newton_proposal_once_smoke()
%TEST_BE2_NEWTON_PROPOSAL_ONCE_SMOKE Smoke-test one damped Newton proposal.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'gmres_tol', 1.0e-7, 'gmres_maxit', 30, ...
        'newton_armijo_c', 1.0e-4, 'newton_require_residual_decrease', true));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
    U_base = BE2_initial_guess_second_order( ...
        fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, ops, params, opts);

    originals = {fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, fields.p_cur, U_base};
    [U_trial, proposal_info] = BE2_newton_proposal_once( ...
        U_base, fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, ...
        fields.p_cur, ops, params, opts);
    [q_trial, ~] = BE2_unpack_unknown_qv(U_trial, ops);
    [q_ok, q_info] = BE2_is_qfield_admissible(q_trial, opts);

    if ~proposal_info.accepted
        error('test_BE2_newton_proposal_once_smoke:NotAccepted', ...
            'Newton proposal was not accepted: %s.', proposal_info.ls_info.reason);
    end
    if proposal_info.trial_residual_norm >= proposal_info.base_residual_norm
        error('test_BE2_newton_proposal_once_smoke:NoResidualDecrease', ...
            'trial residual did not decrease.');
    end
    if ~q_ok
        error('test_BE2_newton_proposal_once_smoke:InadmissibleQ', ...
            'accepted q_trial is inadmissible.');
    end
    if proposal_info.lin_info.final_linear_residual_norm >= ...
            proposal_info.lin_info.initial_linear_residual_norm
        error('test_BE2_newton_proposal_once_smoke:NoLinearDecrease', ...
            'GMRES linear residual did not decrease.');
    end
    if any(~isfinite(U_trial(:))) || ~isfinite(proposal_info.trial_residual_norm)
        error('test_BE2_newton_proposal_once_smoke:NonFinite', ...
            'proposal output contains NaN/Inf.');
    end

    mutation_error = max([norm(fields.q_cur(:) - originals{1}(:), inf), ...
        norm(fields.q_prev(:) - originals{2}(:), inf), ...
        norm(fields.v_cur(:) - originals{3}(:), inf), ...
        norm(fields.v_prev(:) - originals{4}(:), inf), ...
        norm(fields.p_cur(:) - originals{5}(:), inf), ...
        norm(U_base(:) - originals{6}(:), inf)]);
    assert_below(mutation_error, 0, 'input mutation');

    diag = struct();
    diag.accepted = proposal_info.accepted;
    diag.base_residual_norm = proposal_info.base_residual_norm;
    diag.trial_residual_norm = proposal_info.trial_residual_norm;
    diag.residual_reduction_ratio = proposal_info.residual_reduction_ratio;
    diag.alpha = proposal_info.alpha;
    diag.num_backtracks = proposal_info.ls_info.num_backtracks;
    diag.linear_residual_reduction_ratio = proposal_info.linear_residual_reduction_ratio;
    diag.q_min_lambda = q_info.min_lambda;
    diag.q_max_lambda = q_info.max_lambda;
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_newton_proposal_once_smoke:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
