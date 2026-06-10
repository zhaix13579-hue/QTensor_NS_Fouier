function diag = test_BE2_make_startup_history_from_step1()
%TEST_BE2_MAKE_STARTUP_HISTORY_FROM_STEP1 Step-1 history feeds step-2 smoke.
    [state0, ops, params, opts] = setup_case();
    [history, startup_info] = BE2_make_startup_history_from_step1(state0, ops, params, opts);
    [state2, step2_info] = BE2_step2_newton_smoke( ...
        history.q_prev, history.q_cur, history.v_prev, history.v_cur, ...
        history.p_cur, ops, params, opts);

    if ~startup_info.converged || ~strcmp(history.startup_source, 'fft_first_order_startup')
        error('test_BE2_make_startup_history_from_step1:BadStartup', ...
            'startup history should come from FFT first-order startup.');
    end
    if step2_info.final_residual_norm >= step2_info.initial_residual_norm || ...
            step2_info.residual_reduction_ratio > 1.0e-6
        error('test_BE2_make_startup_history_from_step1:BadStep2Residual', ...
            'second-order smoke step did not reduce residual after startup.');
    end
    if ~step2_info.q_admissible || step2_info.div_after_projection > 1.0e-7
        error('test_BE2_make_startup_history_from_step1:BadStep2State', ...
            'second-order smoke output is not admissible/projected enough.');
    end
    if any(~isfinite(state2.q_cur(:))) || any(~isfinite(state2.v_cur(:))) || ...
            any(~isfinite(state2.p_cur(:)))
        error('test_BE2_make_startup_history_from_step1:NonFinite', ...
            'second-order smoke state contains NaN/Inf.');
    end

    diag = struct();
    diag.startup_final_residual_norm = startup_info.final_residual_norm;
    diag.startup_div_after_projection = startup_info.div_after_projection;
    diag.step2_initial_residual_norm = step2_info.initial_residual_norm;
    diag.step2_final_residual_norm = step2_info.final_residual_norm;
    diag.step2_residual_reduction_ratio = step2_info.residual_reduction_ratio;
    diag.step2_div_after_projection = step2_info.div_after_projection;
    diag.step2_q_admissible = step2_info.q_admissible;
end

function [state0, ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'gmres_tol', 1.0e-7, ...
        'gmres_maxit', 30, 'newton_smoke_max_iter', 6));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
    state0 = struct('q_cur', fields.q_cur, 'v_cur', fields.v_cur, ...
        'p_cur', fields.p_cur, 't_cur', 0, 'step', 0);
end
