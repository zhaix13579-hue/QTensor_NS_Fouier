function diag = test_BE2_apply_startup_policy()
%TEST_BE2_APPLY_STARTUP_POLICY FFT startup policy adapter.
    [state0, ops, params, opts] = setup_case();
    opts.startup_policy = 'fft_first_order_startup';
    [state_start, info] = BE2_apply_startup_policy(state0, ops, params, opts);

    if ~strcmp(info.source, 'fft_first_order_startup') || ...
            ~info.used_first_order_projection || ~info.used_analytic_jvp || ...
            ~info.success
        error('test_BE2_apply_startup_policy:BadInfo', ...
            'FFT startup policy did not report expected metadata.');
    end
    if abs(info.startup_dt_consumed - params.dt) > eps || ...
            state_start.step ~= 1 || abs(state_start.t_cur - params.dt) > eps
        error('test_BE2_apply_startup_policy:BadTimeShift', ...
            'FFT startup should consume one dt.');
    end
    if norm(state_start.q_prev(:) - state0.q_cur(:), inf) > 0 || ...
            norm(state_start.v_prev(:) - state0.v_cur(:), inf) > 0
        error('test_BE2_apply_startup_policy:BadHistoryShift', ...
            'startup history shift is incorrect.');
    end
    if ~info.q_admissible || info.div_after_projection > 1.0e-7 || ...
            abs(info.pressure_mean) > 1.0e-10
        error('test_BE2_apply_startup_policy:BadStateDiagnostics', ...
            'q margin, divergence, or pressure gauge is invalid.');
    end
    if info.proj_info.pressure_update_factor ~= 1
        error('test_BE2_apply_startup_policy:BadProjectionFactor', ...
            'FFT startup must use first-order pressure projection.');
    end

    opts.startup_policy = 'full_parameter_first_order_startup';
    [param_state, param_info] = BE2_apply_startup_policy(state0, ops, params, opts);
    if ~strcmp(param_info.source, 'full_parameter_first_order_startup') || ...
            ~strcmp(param_info.step1_formula, 'full_parameter_first_order') || ...
            ~param_info.used_first_order_projection || ~param_info.used_analytic_jvp || ...
            ~param_info.success
        error('test_BE2_apply_startup_policy:BadParameterizedInfo', ...
            'full-parameter startup policy did not report expected metadata.');
    end
    if ~isempty(param_info.parameter_warning) || ...
            param_info.proj_info.pressure_update_factor ~= 1
        error('test_BE2_apply_startup_policy:BadParameterizedPolicy', ...
            'full-parameter startup should have no FFT parameter warning and must use first-order projection.');
    end
    if param_state.step ~= 1 || abs(param_state.t_cur - params.dt) > eps
        error('test_BE2_apply_startup_policy:BadParameterizedTimeShift', ...
            'full-parameter startup should consume one dt.');
    end

    opts.startup_policy = 'constant_history';
    [constant_state, constant_info] = BE2_apply_startup_policy(state0, ops, params, opts);
    if constant_info.startup_dt_consumed ~= 0 || constant_state.step ~= state0.step
        error('test_BE2_apply_startup_policy:BadConstantHistory', ...
            'constant_history should not consume a startup step.');
    end

    diag = struct();
    diag.source = info.source;
    diag.final_residual_norm = info.final_residual_norm;
    diag.residual_reduction_ratio = info.residual_reduction_ratio;
    diag.div_after_projection = info.div_after_projection;
    diag.pressure_mean = info.pressure_mean;
    diag.q_distance_to_lower = info.q_margin.min_distance_to_lower;
    diag.first_order_projection_factor = info.proj_info.pressure_update_factor;
    diag.parameter_warning_present = ~isempty(info.parameter_warning);
    diag.full_parameter_source = param_info.source;
    diag.full_parameter_residual_reduction_ratio = param_info.residual_reduction_ratio;
    diag.full_parameter_warning_present = ~isempty(param_info.parameter_warning);
    diag.constant_history_dt_consumed = constant_info.startup_dt_consumed;
end

function [state0, ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'gmres_tol', 1.0e-8, ...
        'gmres_maxit', 60, 'newton_smoke_max_iter', 6));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
    state0 = struct('q_cur', fields.q_cur, 'v_cur', fields.v_cur, ...
        'p_cur', fields.p_cur, 't_cur', 0, 'step', 0);
end
