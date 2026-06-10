function [result, run_info] = BE2_run_short_full_continuous_forced_manufactured( ...
    state0, dt, T, ops, params, opts)
%BE2_RUN_SHORT_FULL_CONTINUOUS_FORCED_MANUFACTURED Short experiment-only run.
    if nargin < 5 || isempty(params)
        params = struct();
    end
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    params.dt = dt;
    opts = BE2_default_options(opts);
    validate_config(state0, dt, T, ops);

    steps = round(T / dt);
    state = state0;
    step_infos = cell(steps, 1);
    t_history = NaN(steps, 1);
    q_errors = NaN(steps, 1);
    v_errors = NaN(steps, 1);
    vtilde_errors = NaN(steps, 1);
    div_after = NaN(steps, 1);
    q_margin_lower = NaN(steps, 1);
    residual_ratios = NaN(steps, 1);
    qbar_projection_count = NaN(steps, 1);
    forcing_projection_count = NaN(steps, 1);
    success = true;
    reasons = cell(steps, 1);

    for s = 1:steps
        [state, step_info] = BE2_step2_full_continuous_forced_manufactured_smoke( ...
            state, dt, ops, params, opts);
        step_infos{s} = step_info;
        t_history(s) = state.t_cur;
        q_errors(s) = step_info.q_error;
        v_errors(s) = step_info.v_error;
        vtilde_errors(s) = step_info.vtilde_error;
        div_after(s) = step_info.div_after_projection;
        q_margin_lower(s) = step_info.q_margin.min_distance_to_lower;
        residual_ratios(s) = step_info.residual_reduction_ratio;
        qbar_projection_count(s) = step_info.qbar_projection_count;
        forcing_projection_count(s) = step_info.forcing_projection_count;
        success = success && step_info.step_accepted;
        reasons{s} = step_info.reason;
    end

    final_errors = BE2_full_continuous_forced_error_norms(state, state0.t_cur + T, ...
        ops, params, opts);

    result = state;
    run_info = struct();
    run_info.experiment_only = true;
    run_info.success = success;
    run_info.num_steps = steps;
    run_info.dt = dt;
    run_info.T = T;
    run_info.t_start = state0.t_cur;
    run_info.t_final = state.t_cur;
    run_info.step_infos = step_infos;
    run_info.reasons = reasons;
    run_info.final_errors = final_errors;
    run_info.t_history = t_history;
    run_info.q_errors = q_errors;
    run_info.v_errors = v_errors;
    run_info.vtilde_errors = vtilde_errors;
    run_info.max_div_after_projection = max(div_after);
    run_info.min_q_distance_to_lower = min(q_margin_lower);
    run_info.max_residual_reduction_ratio = max(residual_ratios);
    run_info.max_qbar_projection_count = max(qbar_projection_count);
    run_info.max_forcing_projection_count = max(forcing_projection_count);
    run_info.lightweight_history = struct('t', t_history, ...
        'q_l2', q_errors, 'v_l2', v_errors, 'vtilde_l2', vtilde_errors, ...
        'div_after_projection', div_after, ...
        'q_distance_to_lower', q_margin_lower, ...
        'residual_reduction_ratio', residual_ratios);
end

function validate_config(state0, dt, T, ops)
    if dt <= 0 || T <= 0
        error('BE2_run_short_full_continuous_forced_manufactured:BadTime', ...
            'dt and T must be positive.');
    end
    steps = round(T / dt);
    if steps < 1 || steps > 32 || abs(steps * dt - T) > 1.0e-12 * max(1, T)
        error('BE2_run_short_full_continuous_forced_manufactured:BadStepCount', ...
            'T must be divisible by dt with at most 32 smoke steps.');
    end
    if ~isfield(state0, 'q_cur') || ~isequal(size(state0.q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_run_short_full_continuous_forced_manufactured:BadState', ...
            'state0 must contain q_cur with Ny-by-Nx-by-5 shape.');
    end
end
