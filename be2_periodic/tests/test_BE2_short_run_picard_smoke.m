function diag = test_BE2_short_run_picard_smoke()
%TEST_BE2_SHORT_RUN_PICARD_SMOKE Runs 3 tiny Picard-smoke steps.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 5.0e-6, 'rho_s', 1.2, ...
        'eta', 0.8, 'c', 0.7, 'zeta', 1.0, 'I22', 0.9, 'm0', 1.3, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2e-2, ...
        'closure_diagnostics', true, 'picard_max_iter', 5, ...
        'picard_omega_q', 0.04, 'picard_omega_v', 0.04, ...
        'picard_res_tol', 1e-10, 'admissibility_margin', 1e-10));
    fields = BE2_make_deterministic_fields(ops, params, opts, 31);

    q_prev = fields.q_prev;
    q_cur = fields.q_cur;
    v_prev = fields.v_prev;
    v_cur = fields.v_cur;
    p_cur = fields.p_cur;

    nsteps = 3;
    q_ok = false(nsteps, 1);
    div_after = zeros(nsteps, 1);
    div_ratio = zeros(nsteps, 1);
    residual_ratio = zeros(nsteps, 1);

    for step = 1:nsteps
        [state_new, step_info] = BE2_step2_picard_smoke( ...
            q_prev, q_cur, v_prev, v_cur, p_cur, ops, params, opts);
        q_ok(step) = step_info.q_admissible;
        div_after(step) = step_info.div_after_projection;
        div_ratio(step) = step_info.div_after_projection / max(1e-30, step_info.div_before_projection);
        residual_ratio(step) = step_info.solve_info.final_residual_norm ...
            / step_info.solve_info.initial_residual_norm;

        if ~q_ok(step) || div_after(step) > 1e-7 || residual_ratio(step) >= 1
            error('test_BE2_short_run_picard_smoke:StepFailed', ...
                'step %d failed smoke criteria.', step);
        end

        q_prev = state_new.q_prev;
        q_cur = state_new.q_cur;
        v_prev = state_new.v_prev;
        v_cur = state_new.v_cur;
        p_cur = state_new.p_cur;
    end

    diag = struct();
    diag.steps = nsteps;
    diag.q_admissible_all = all(q_ok);
    diag.max_div_after_projection = max(div_after);
    diag.max_div_reduction_ratio = max(div_ratio);
    diag.max_residual_reduction_ratio = max(residual_ratio);
    diag.residual_reduction_ratios = residual_ratio.';
end
