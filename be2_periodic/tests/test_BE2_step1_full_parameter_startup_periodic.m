function diag = test_BE2_step1_full_parameter_startup_periodic()
%TEST_BE2_STEP1_FULL_PARAMETER_STARTUP_PERIODIC One full-parameter startup step.
    [state0, ops, params, opts] = setup_case();
    [state1, info] = BE2_step1_full_parameter_startup_periodic(state0, ops, params, opts);

    if ~strcmp(info.source, 'full_parameter_first_order_startup') || ...
            ~strcmp(info.step1_formula, 'full_parameter_first_order')
        error('test_BE2_step1_full_parameter_startup_periodic:BadSource', ...
            'full-parameter startup reported wrong source/formula.');
    end
    if ~info.converged || ~info.q_admissible || ~info.used_analytic_jvp || ...
            ~info.used_first_order_projection
        error('test_BE2_step1_full_parameter_startup_periodic:BadInfoFlags', ...
            'full-parameter startup should converge with admissible q and analytic JVP.');
    end
    if info.final_residual_norm >= info.initial_residual_norm || ...
            info.residual_reduction_ratio > 1.0e-6
        error('test_BE2_step1_full_parameter_startup_periodic:WeakResidualDecrease', ...
            'full-parameter startup residual did not decrease strongly enough.');
    end
    if info.proj_info.pressure_update_factor ~= 1 || ...
            info.div_after_projection > 1.0e-7 || abs(info.pressure_mean) > 1.0e-10
        error('test_BE2_step1_full_parameter_startup_periodic:BadProjection', ...
            'full-parameter startup must keep first-order pressure projection.');
    end
    if state1.step ~= 1 || abs(state1.t_cur - (state0.t_cur + params.dt)) > eps || ...
            norm(state1.q_prev(:) - state0.q_cur(:), inf) > 0 || ...
            norm(state1.v_prev(:) - state0.v_cur(:), inf) > 0
        error('test_BE2_step1_full_parameter_startup_periodic:BadHistory', ...
            'full-parameter startup history metadata is wrong.');
    end
    if any(~isfinite(state1.q_cur(:))) || any(~isfinite(state1.v_cur(:))) || ...
            any(~isfinite(state1.p_cur(:)))
        error('test_BE2_step1_full_parameter_startup_periodic:NonFinite', ...
            'full-parameter startup state contains NaN/Inf.');
    end

    diag = struct();
    diag.initial_residual_norm = info.initial_residual_norm;
    diag.final_residual_norm = info.final_residual_norm;
    diag.residual_reduction_ratio = info.residual_reduction_ratio;
    diag.newton_iterations = info.newton_iterations;
    diag.gmres_iterations = info.gmres_iterations;
    diag.div_after_projection = info.div_after_projection;
    diag.pressure_mean = info.pressure_mean;
    diag.q_distance_to_lower = info.q_distance_to_lower;
    diag.first_order_projection_factor = info.proj_info.pressure_update_factor;
    diag.source = info.source;
    diag.step1_formula = info.step1_formula;
end

function [state0, ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'gmres_tol', 1.0e-8, 'gmres_maxit', 60, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-10));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
    state0 = struct('q_cur', fields.q_cur, 'v_cur', fields.v_cur, ...
        'p_cur', fields.p_cur, 't_cur', 0, 'step', 0);
end
