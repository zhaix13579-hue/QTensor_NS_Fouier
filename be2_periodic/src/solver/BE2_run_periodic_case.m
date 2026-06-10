function [result, run_info] = BE2_run_periodic_case(opts)
%BE2_RUN_PERIODIC_CASE Production-candidate periodic BE2 solver workflow.
%   Runs startup followed by second-order periodic BE2 steps.  This is a
%   production-candidate interface, not a fully production-validated solver.
    t_total = tic;
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    prof = BE2_periodic_profile_context(opts);
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    if opts.use_safe_cache || opts.use_preallocation_buffers
        opts.safe_cache = BE2_make_periodic_safe_cache(ops, params, opts);
    end
    if opts.use_constant_spectral_cache
        opts.constant_spectral_cache = BE2_apply_constant_spectral_cache( ...
            ops, params, opts);
    end
    if opts.use_shape_only_buffers
        opts.shape_only_buffer = make_shape_only_buffer(ops);
    end

    result = struct();
    history = repmat(empty_diag(), opts.num_steps + 1, 1);
    saved = repmat(empty_state_light(opts), 0, 1);
    success = true;
    reason = 'completed';
    newton_failure_count = 0;

    try
        state0 = BE2_make_periodic_initial_state(ops, params, opts);
    catch err
        result.final_state = struct();
        result.saved_states_light = saved;
        result.history = history([]);
        result.summary = struct();
        run_info = failed_run_info(classify_initial_state_failure(err), 0, t_total);
        run_info.failure_detail = err.message;
        return;
    end
    q0_margin = BE2_q_margin_diagnostics(state0.q_cur, opts);
    if opts.stop_on_q_inadmissible && ~q0_margin.is_admissible
        result.final_state = state0;
        result.saved_states_light = make_saved_state(state0, opts);
        result.history = history([]);
        result.summary = struct();
        run_info = failed_run_info('q_inadmissible_initial_state', 0, t_total);
        return;
    end

    history(1) = initial_diag(state0, q0_margin, ops);
    saved = append_saved(saved, state0, opts);

    [state, startup_info] = BE2_step1_full_parameter_startup_periodic( ...
        state0, ops, params, opts);
    completed = 1;
    startup_step = startup_to_step_info(startup_info);
    history(2) = collect_diag(state, startup_step, opts, prof);
    saved = append_saved(saved, state, opts);
    if ~startup_info.converged && opts.stop_on_newton_failure
        success = false;
        reason = ['startup_failure:' startup_info.reason];
        newton_failure_count = 1;
    end

    while success && completed < opts.num_steps
        [state_next, step_info] = BE2_step_periodic_second_order(state, ops, params, opts);
        completed = completed + 1;
        history(completed + 1) = collect_diag(state_next, step_info, opts, prof);
        saved = append_saved(saved, state_next, opts);
        state = state_next;
        if ~step_info.success
            if startsWith(string(step_info.reason), "newton_failure")
                newton_failure_count = newton_failure_count + 1;
            end
            if should_stop(step_info, opts)
                success = false;
                reason = char(step_info.reason);
            end
        end
    end

    history = history(1:completed + 1);
    result.final_state = state;
    result.saved_states_light = saved;
    result.history = history;
    result.summary = BE2_periodic_solver_summary(history);
    run_info = summarize_run(success, reason, completed, history, ...
        newton_failure_count, t_total);
    result.summary.run_info = run_info;

    if opts.save_lightweight
        if opts.use_batch_export
            exports = BE2_batch_export_periodic_history(result, run_info, opts);
            result.output_path = exports.output_path;
            result.batch_export = exports;
        else
            result.output_path = BE2_save_periodic_run_lightweight(result, opts);
        end
    end
end

function buffer = make_shape_only_buffer(ops)
    buffer = struct();
    buffer.unknown = zeros(8 * ops.Nx * ops.Ny, 1);
    buffer.q = zeros(ops.Ny, ops.Nx, 5);
    buffer.v = zeros(ops.Ny, ops.Nx, 3);
end

function diag = collect_diag(state, step_info, opts, prof)
    if prof.enabled
        diag_fun = @() BE2_collect_step_diagnostics(state, step_info, opts);
        diag = BE2_periodic_timed_function_call(diag_fun, prof, ...
            'diagnostics');
    else
        diag = BE2_collect_step_diagnostics(state, step_info, opts);
    end
end

function tf = should_stop(step_info, opts)
    reason = string(step_info.reason);
    tf = false;
    if startsWith(reason, "closure_failure") && opts.stop_on_closure_failure
        tf = true;
    elseif startsWith(reason, "newton_failure") && opts.stop_on_newton_failure
        tf = true;
    elseif contains(reason, "q_inadmissible") && opts.stop_on_q_inadmissible
        tf = true;
    elseif ~step_info.success
        tf = true;
    end
end

function reason = classify_initial_state_failure(err)
    txt = lower([err.identifier ' ' err.message]);
    if contains(txt, 'admissible')
        reason = 'q_inadmissible_initial_state';
    else
        reason = 'initial_state_failure';
    end
end

function step = startup_to_step_info(info)
    step = struct();
    step.success = logical(info.converged);
    step.reason = info.reason;
    step.newton_iterations = info.newton_iterations;
    step.gmres_iterations = info.gmres_iterations;
    step.initial_residual_norm = info.initial_residual_norm;
    step.final_residual_norm = info.final_residual_norm;
    step.residual_reduction_ratio = info.residual_reduction_ratio;
    step.q_margin_min = info.q_margin.min_distance_to_lower;
    step.qbar_projection_count = info.closure_old_projection_count;
    step.div_after_projection = info.div_after_projection;
    step.pressure_mean = info.pressure_mean;
    step.runtime = NaN;
    step.closure = struct('max_closure_iter', NaN, ...
        'max_closure_grad_norm', NaN, 'closure_reset_count', NaN, ...
        'closure_failure_count', 0, 'closure_line_search_failure_count', NaN);
end

function diag = initial_diag(state0, q_margin, ops)
    diag = empty_diag();
    diag.time = state0.t_cur;
    diag.step = state0.step;
    diag.success = true;
    diag.reason = "initial_state";
    diag.q_margin_min = q_margin.min_distance_to_lower;
    diag.div_after_projection = norm(BE2_periodic_divergence(state0.v_cur, ops), 2);
    diag.pressure_mean = mean(state0.p_cur(:));
end

function info = summarize_run(success, reason, completed, history, newton_failures, t_total)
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

function info = failed_run_info(reason, completed, t_total)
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

function saved = append_saved(saved, state, opts)
    if opts.output_stride <= 0
        return;
    end
    if mod(state.step, opts.output_stride) == 0 || state.step == opts.num_steps
        saved(end + 1, 1) = make_saved_state(state, opts);
    end
end

function light = make_saved_state(state, opts)
    light = struct();
    light.q_cur = state.q_cur;
    light.v_cur = state.v_cur;
    light.p_cur = state.p_cur;
    light.time = state.t_cur;
    light.step = state.step;
    if isfield(opts, 'save_restart_history') && opts.save_restart_history
        light.q_prev = state.q_prev;
        light.v_prev = state.v_prev;
    end
end

function d = empty_diag()
    d = struct('time', NaN, 'step', NaN, 'success', false, ...
        'reason', "", 'newton_iterations', NaN, 'gmres_iterations', NaN, ...
        'initial_residual_norm', NaN, 'final_residual_norm', NaN, ...
        'residual_reduction_ratio', NaN, 'q_margin_min', NaN, ...
        'qbar_projection_count', NaN, 'div_after_projection', NaN, ...
        'pressure_mean', NaN, 'closure_max_iter', NaN, ...
        'closure_max_grad_norm', NaN, 'closure_reset_count', NaN, ...
        'closure_failure_count', NaN, ...
        'closure_line_search_failure_count', NaN, 'runtime', NaN);
end

function s = empty_state_light(opts)
    s = struct('q_cur', [], 'v_cur', [], 'p_cur', [], 'time', NaN, 'step', NaN);
    if nargin > 0 && isfield(opts, 'save_restart_history') && ...
            opts.save_restart_history
        s.q_prev = [];
        s.v_prev = [];
    end
end
