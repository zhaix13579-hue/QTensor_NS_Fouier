function diag = test_BE2_step2_forced_manufactured_smoke()
%TEST_BE2_STEP2_FORCED_MANUFACTURED_SMOKE One forced manufactured step.
    [ops, params, opts] = setup_case();
    tn = 1.0e-3;
    state_old = exact_state_old(tn, params.dt, ops, params, opts);
    [state_new, step_info] = BE2_step2_forced_manufactured_smoke( ...
        state_old, tn, params.dt, ops, params, opts);
    required = {'q_prev', 'q_cur', 'v_prev', 'v_cur', 'p_cur', 'v_tilde_new'};
    for k = 1:numel(required)
        if ~isfield(state_new, required{k})
            error('test_BE2_step2_forced_manufactured_smoke:MissingField', ...
                'state_new missing %s.', required{k});
        end
    end
    if ~step_info.step_accepted || ~step_info.used_analytic_jvp
        error('test_BE2_step2_forced_manufactured_smoke:BadStepStatus', ...
            'forced manufactured step was not accepted.');
    end
    if step_info.final_residual_norm > 1.0e-9 || ...
            step_info.residual_reduction_ratio > 1.0e-2
        error('test_BE2_step2_forced_manufactured_smoke:WeakSolve', ...
            'forced Newton smoke solve did not reduce residual enough.');
    end
    if ~step_info.q_admissible || step_info.q_margin.min_distance_to_lower < 0.25
        error('test_BE2_step2_forced_manufactured_smoke:BadQ', ...
            'q_new is not safely admissible.');
    end
    if step_info.div_after_projection > 1.0e-8 || abs(step_info.pressure_mean) > 1.0e-10
        error('test_BE2_step2_forced_manufactured_smoke:ProjectionBad', ...
            'projection diagnostics are not acceptable.');
    end
    if step_info.errors.q_l2 > 1.0e-8 || step_info.errors.v_l2 > 1.0e-8 || ...
            step_info.errors.vtilde_l2 > 1.0e-8
        error('test_BE2_step2_forced_manufactured_smoke:LargeError', ...
            'forced manufactured step did not recover exact q/v.');
    end

    diag = struct();
    diag.initial_residual_norm = step_info.initial_residual_norm;
    diag.final_residual_norm = step_info.final_residual_norm;
    diag.residual_reduction_ratio = step_info.residual_reduction_ratio;
    diag.q_l2 = step_info.errors.q_l2;
    diag.v_l2 = step_info.errors.v_l2;
    diag.vtilde_l2 = step_info.errors.vtilde_l2;
    diag.p_zero_mean_l2 = step_info.errors.p_zero_mean_l2;
    diag.gradp_l2 = step_info.errors.gradp_l2;
    diag.div_after_projection = step_info.div_after_projection;
    diag.q_distance_to_lower = step_info.q_margin.min_distance_to_lower;
    diag.used_analytic_jvp = step_info.used_analytic_jvp;
end

function state = exact_state_old(tn, dt, ops, params, opts)
    ex_prev = BE2_manufactured_qv_solution(tn - dt, ops, params, opts);
    ex_cur = BE2_manufactured_qv_solution(tn, ops, params, opts);
    state = struct();
    state.q_prev = ex_prev.q;
    state.q_cur = ex_cur.q;
    state.v_prev = ex_prev.v;
    state.v_cur = ex_cur.v;
    state.p_cur = ex_cur.p;
    state.t_cur = tn;
    state.step = 0;
end

function [ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 5.0e-4, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'gmres_tol', 1.0e-9, 'gmres_maxit', 40, ...
        'newton_smoke_max_iter', 8, 'newton_smoke_res_tol', 1.0e-11, ...
        'forced_initial_guess_policy', 'perturbed_exact', ...
        'forced_initial_perturbation', 1.0e-7));
end

