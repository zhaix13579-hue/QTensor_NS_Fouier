function diag = test_BE2_step2_continuous_forced_manufactured_smoke()
%TEST_BE2_STEP2_CONTINUOUS_FORCED_MANUFACTURED_SMOKE One continuous step.
    [ops, params, opts] = setup_case();
    state = exact_initial_state(params.dt, ops, params, opts);
    [state_new, step_info] = BE2_step2_continuous_forced_manufactured_smoke( ...
        state, 0.0, params.dt, ops, params, opts);
    if ~step_info.step_accepted || ~step_info.used_analytic_jvp
        error('test_BE2_step2_continuous_forced_manufactured_smoke:BadStep', ...
            'continuous forced step was not accepted.');
    end
    if ~step_info.q_admissible || step_info.q_margin.min_distance_to_lower < 0.25
        error('test_BE2_step2_continuous_forced_manufactured_smoke:BadQ', ...
            'q_new is not safely admissible.');
    end
    if step_info.div_after_projection > 1.0e-10 || abs(step_info.pressure_mean) > 1.0e-10
        error('test_BE2_step2_continuous_forced_manufactured_smoke:BadProjection', ...
            'projection diagnostics are not acceptable.');
    end
    if step_info.errors.v_l2 <= 0 || step_info.errors.v_l2 > 1.0e-8 || ...
            step_info.errors.q_l2 > 1.0e-8
        error('test_BE2_step2_continuous_forced_manufactured_smoke:BadErrors', ...
            'continuous forced step errors are outside smoke bounds.');
    end
    if ~isequal(size(state_new.q_cur), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(state_new.v_cur), [ops.Ny, ops.Nx, 3])
        error('test_BE2_step2_continuous_forced_manufactured_smoke:BadState', ...
            'state_new shapes are incorrect.');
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

function state = exact_initial_state(dt, ops, params, opts)
    ex_prev = BE2_manufactured_qv_solution(-dt, ops, params, opts);
    ex_cur = BE2_manufactured_qv_solution(0, ops, params, opts);
    state = struct('q_prev', ex_prev.q, 'q_cur', ex_cur.q, ...
        'v_prev', ex_prev.v, 'v_cur', ex_cur.v, 'p_cur', ex_cur.p, ...
        't_cur', 0.0, 'step', 0);
end

function [ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-3, 'rho_s', 1.1, 'eta', 0.6));
    opts = BE2_default_options(struct('continuous_forced_model', 'velocity_pressure_only', ...
        'gmres_tol', 1.0e-10, 'gmres_maxit', 40, 'newton_smoke_max_iter', 4, ...
        'newton_smoke_res_tol', 1.0e-12));
end

