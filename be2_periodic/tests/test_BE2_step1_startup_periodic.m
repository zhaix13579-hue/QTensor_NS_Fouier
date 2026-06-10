function diag = test_BE2_step1_startup_periodic()
%TEST_BE2_STEP1_STARTUP_PERIODIC One first-order FFT startup step.
    [state0, ops, params, opts] = setup_case();
    state0_copy = state0;
    [state1, info] = BE2_step1_startup_periodic(state0, ops, params, opts);

    required = {'q_prev', 'q_cur', 'v_prev', 'v_cur', 'p_cur', 't_cur', 'step'};
    for k = 1:numel(required)
        if ~isfield(state1, required{k})
            error('test_BE2_step1_startup_periodic:MissingField', ...
                'state1 missing %s.', required{k});
        end
    end
    if norm(state1.q_prev(:) - state0.q_cur(:), inf) > 0 || ...
            norm(state1.v_prev(:) - state0.v_cur(:), inf) > 0
        error('test_BE2_step1_startup_periodic:BadStateShift', ...
            'startup history did not preserve old state as previous state.');
    end
    if state1.step ~= 1 || abs(state1.t_cur - (state0.t_cur + params.dt)) > eps
        error('test_BE2_step1_startup_periodic:BadStepTime', ...
            'startup step/time metadata is wrong.');
    end
    if ~info.converged || ~info.q_admissible || ~info.used_analytic_jvp || ...
            ~info.used_first_order_projection
        error('test_BE2_step1_startup_periodic:BadInfoFlags', ...
            'startup should converge with admissible q and analytic JVP.');
    end
    if info.final_residual_norm >= info.initial_residual_norm || ...
            info.residual_reduction_ratio > 1.0e-6
        error('test_BE2_step1_startup_periodic:WeakResidualDecrease', ...
            'startup residual did not decrease strongly enough.');
    end
    if info.div_after_projection > 1.0e-7 || abs(info.pressure_mean) > 1.0e-10
        error('test_BE2_step1_startup_periodic:BadProjection', ...
            'startup first-order projection diagnostics are too large.');
    end
    if any_nonfinite_state(state1)
        error('test_BE2_step1_startup_periodic:NonFinite', ...
            'startup state contains NaN/Inf.');
    end
    if norm(state0.q_cur(:) - state0_copy.q_cur(:), inf) > 0 || ...
            norm(state0.v_cur(:) - state0_copy.v_cur(:), inf) > 0 || ...
            norm(state0.p_cur(:) - state0_copy.p_cur(:), inf) > 0
        error('test_BE2_step1_startup_periodic:InputMutated', ...
            'startup mutated input state0.');
    end

    diag = struct();
    diag.initial_residual_norm = info.initial_residual_norm;
    diag.final_residual_norm = info.final_residual_norm;
    diag.residual_reduction_ratio = info.residual_reduction_ratio;
    diag.newton_iterations = info.newton_iterations;
    diag.gmres_iterations = info.gmres_iterations;
    diag.div_before_projection = info.div_before_projection;
    diag.div_after_projection = info.div_after_projection;
    diag.pressure_mean = info.pressure_mean;
    diag.q_distance_to_lower = info.q_margin.min_distance_to_lower;
    diag.used_first_order_projection = info.used_first_order_projection;
    diag.used_analytic_jvp = info.used_analytic_jvp;
    diag.source = info.source;
end

function [state0, ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'gmres_tol', 1.0e-8, ...
        'gmres_maxit', 60, 'newton_smoke_max_iter', 6));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
    state0 = struct('q_cur', fields.q_cur, 'v_cur', fields.v_cur, ...
        'p_cur', fields.p_cur, 't_cur', 0, 'step', 0);
end

function tf = any_nonfinite_state(s)
    tf = any(~isfinite(s.q_prev(:))) || any(~isfinite(s.q_cur(:))) || ...
        any(~isfinite(s.v_prev(:))) || any(~isfinite(s.v_cur(:))) || ...
        any(~isfinite(s.p_cur(:)));
end
