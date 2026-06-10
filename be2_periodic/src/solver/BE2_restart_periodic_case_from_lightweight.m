function [result, run_info] = BE2_restart_periodic_case_from_lightweight(path, restart_opts)
%BE2_RESTART_PERIODIC_CASE_FROM_LIGHTWEIGHT Continue from restart-capable output.
    t_total = tic;
    if nargin < 2 || isempty(restart_opts)
        restart_opts = struct();
    end
    loaded = BE2_load_periodic_run_lightweight(path);
    opts = BE2_make_periodic_solver_options(merge_options( ...
        loaded.options, restart_opts));

    result = struct();
    result.loaded = loaded;
    result.final_state = loaded.final_state;
    result.saved_states_light = loaded.saved_states_light;
    result.history = loaded.history;
    result.summary = loaded.summary;

    if ~loaded.has_restart_history
        run_info = failed_info('insufficient_history_for_second_order_restart', ...
            0, t_total);
        result.summary.run_info = run_info;
        return;
    end

    state = state_from_light(loaded.final_state);
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    extra_steps = opts.num_steps;
    history = loaded.history(:);
    saved = loaded.saved_states_light(:);
    success = true;
    reason = 'completed';
    newton_failure_count = 0;
    completed = 0;

    while success && completed < extra_steps
        [state_next, step_info] = BE2_step_periodic_second_order( ...
            state, ops, params, opts);
        completed = completed + 1;
        history(end + 1, 1) = BE2_collect_step_diagnostics( ...
            state_next, step_info, opts); %#ok<AGROW>
        if should_save_state(state_next, opts, loaded.final_state.step + extra_steps)
            saved(end + 1, 1) = make_restart_saved_state(state_next, opts); %#ok<AGROW>
        end
        state = state_next;
        if ~step_info.success
            if startsWith(string(step_info.reason), "newton_failure")
                newton_failure_count = newton_failure_count + 1;
            end
            success = false;
            reason = char(step_info.reason);
        end
    end

    result.final_state = state;
    result.saved_states_light = saved;
    result.history = history;
    result.summary = BE2_periodic_solver_summary(history);
    run_info = summarize_restart(success, reason, completed, history, ...
        newton_failure_count, t_total);
    result.summary.run_info = run_info;
end

function merged = merge_options(base_opts, override_opts)
    if nargin < 1 || isempty(base_opts)
        merged = struct();
    else
        merged = base_opts;
    end
    if nargin < 2 || isempty(override_opts)
        return;
    end
    names = fieldnames(override_opts);
    for k = 1:numel(names)
        merged.(names{k}) = override_opts.(names{k});
    end
end

function state = state_from_light(light)
    required = {'q_prev', 'q_cur', 'v_prev', 'v_cur', 'p_cur', 'time', 'step'};
    for k = 1:numel(required)
        if ~isfield(light, required{k})
            error('BE2_restart_periodic_case_from_lightweight:MissingStateField', ...
                'saved state lacks %s.', required{k});
        end
    end
    state = struct();
    state.q_prev = light.q_prev;
    state.q_cur = light.q_cur;
    state.v_prev = light.v_prev;
    state.v_cur = light.v_cur;
    state.p_cur = light.p_cur;
    state.t_cur = light.time;
    state.step = light.step;
end

function tf = should_save_state(state, opts, final_step)
    tf = opts.output_stride > 0 && ...
        (mod(state.step, opts.output_stride) == 0 || state.step == final_step);
end

function light = make_restart_saved_state(state, opts)
    light = struct();
    light.q_cur = state.q_cur;
    light.v_cur = state.v_cur;
    light.p_cur = state.p_cur;
    light.time = state.t_cur;
    light.step = state.step;
    if opts.save_restart_history
        light.q_prev = state.q_prev;
        light.v_prev = state.v_prev;
    end
end

function info = summarize_restart(success, reason, completed, history, newton_failures, t_total)
    summary = BE2_periodic_solver_summary(history);
    info = struct();
    info.success = logical(success);
    info.reason = char(reason);
    info.num_steps_completed = completed;
    info.max_residual_reduction_ratio = summary.max_residual_reduction_ratio;
    info.max_div_after_projection = summary.max_div_after_projection;
    info.min_q_margin = summary.min_q_margin;
    info.max_closure_iter = summary.max_closure_iter;
    info.max_closure_grad_norm = summary.max_closure_grad_norm;
    info.closure_failure_count = summary.closure_failure_count;
    info.newton_failure_count = newton_failures;
    info.runtime_total = toc(t_total);
end

function info = failed_info(reason, completed, t_total)
    info = struct();
    info.success = false;
    info.reason = reason;
    info.num_steps_completed = completed;
    info.max_residual_reduction_ratio = NaN;
    info.max_div_after_projection = NaN;
    info.min_q_margin = NaN;
    info.max_closure_iter = NaN;
    info.max_closure_grad_norm = NaN;
    info.closure_failure_count = NaN;
    info.newton_failure_count = 0;
    info.runtime_total = toc(t_total);
end
