function longrun = BE2_run_periodic_capped_long_smoke(opts)
%BE2_RUN_PERIODIC_CAPPED_LONG_SMOKE Bounded long-run workflow with cap.
    t_total = tic;
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    raw = opts;
    raw.Nx = get_raw_value(raw, 'Nx', 8);
    raw.Ny = get_raw_value(raw, 'Ny', 8);
    raw.num_steps = get_raw_value(raw, 'num_steps', 12);
    raw.T = [];
    raw.initial_case = get_raw_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.save_lightweight = get_raw_value(raw, 'save_lightweight', true);
    raw.save_restart_history = get_raw_value(raw, 'save_restart_history', true);
    raw.output_stride = get_raw_value(raw, 'output_stride', 2);
    opts = BE2_make_periodic_solver_options(raw);
    runtime_cap = get_raw_value(raw, 'runtime_cap_seconds', 120);
    logger = BE2_periodic_progress_logger(raw);

    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    history = repmat(empty_diag(), opts.num_steps + 1, 1);
    saved = repmat(empty_state_light(opts), 0, 1);
    progress = logger.records;
    completed = 0;
    success = true;
    reason = 'completed';
    newton_failure_count = 0;

    try
        state = BE2_make_periodic_initial_state(ops, params, opts);
    catch err
        result = failed_result(history, saved);
        run_info = failed_run_info(classify_initial_state_failure(err), ...
            completed, t_total);
        longrun = package_longrun(result, run_info, opts, logger, progress, ...
            "unresolved", runtime_cap);
        longrun.failure_detail = err.message;
        return;
    end

    q0_margin = BE2_q_margin_diagnostics(state.q_cur, opts);
    history(1) = initial_diag(state, q0_margin, ops);
    progress = append_progress(progress, history(1), toc(t_total), logger);
    saved = append_saved(saved, state, opts, false);

    if cap_reached(t_total, runtime_cap)
        success = false;
        reason = 'runtime_cap_reached';
    end

    if success
        [state, startup_info] = BE2_step1_full_parameter_startup_periodic( ...
            state, ops, params, opts);
        completed = 1;
        startup_step = startup_to_step_info(startup_info);
        history(2) = BE2_collect_step_diagnostics(state, startup_step, opts);
        progress = append_progress(progress, history(2), toc(t_total), logger);
        saved = append_saved(saved, state, opts, false);
        if ~startup_info.converged && opts.stop_on_newton_failure
            success = false;
            reason = ['startup_failure:' startup_info.reason];
            newton_failure_count = 1;
        elseif cap_reached(t_total, runtime_cap) && completed < opts.num_steps
            success = false;
            reason = 'runtime_cap_reached';
        end
    end

    while success && completed < opts.num_steps
        [state_next, step_info] = BE2_step_periodic_second_order( ...
            state, ops, params, opts);
        completed = completed + 1;
        history(completed + 1) = BE2_collect_step_diagnostics( ...
            state_next, step_info, opts);
        progress = append_progress(progress, history(completed + 1), ...
            toc(t_total), logger);
        saved = append_saved(saved, state_next, opts, false);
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
        if success && cap_reached(t_total, runtime_cap) && ...
                completed < opts.num_steps
            success = false;
            reason = 'runtime_cap_reached';
        end
    end

    if exist('state', 'var')
        saved = append_saved(saved, state, opts, true);
    end
    history = history(1:completed + 1);
    result = struct();
    result.final_state = state;
    result.saved_states_light = saved;
    result.history = history;
    result.summary = BE2_periodic_solver_summary(history);
    run_info = summarize_run(success, reason, completed, history, ...
        newton_failure_count, t_total);
    result.summary.run_info = run_info;
    if opts.save_lightweight
        result.output_path = BE2_save_periodic_run_lightweight(result, opts);
    end

    check = BE2_check_periodic_solver_diagnostic_thresholds(result, ...
        run_info, opts);
    conclusion = choose_conclusion(run_info, check);
    longrun = package_longrun(result, run_info, opts, logger, progress, ...
        conclusion, runtime_cap);
    longrun.threshold_check = check;
end

function longrun = package_longrun(result, run_info, opts, logger, progress, ...
        conclusion, runtime_cap)
    profile = BE2_periodic_long_run_diagnostics_summary(result, opts);
    longrun = struct();
    longrun.success = logical(get_field(run_info, 'success', false));
    longrun.reason = string(get_field(run_info, 'reason', 'unknown'));
    longrun.conclusion = conclusion;
    longrun.num_steps_completed = get_field(run_info, ...
        'num_steps_completed', 0);
    longrun.runtime_total = get_field(run_info, 'runtime_total', NaN);
    longrun.max_div_after_projection = get_field(run_info, ...
        'max_div_after_projection', NaN);
    longrun.min_q_margin = get_field(run_info, 'min_q_margin', NaN);
    longrun.max_closure_iter = get_field(run_info, 'max_closure_iter', NaN);
    longrun.max_closure_grad_norm = get_field(run_info, ...
        'max_closure_grad_norm', NaN);
    longrun.closure_failure_count = get_field(run_info, ...
        'closure_failure_count', NaN);
    longrun.newton_failure_count = get_field(run_info, ...
        'newton_failure_count', NaN);
    longrun.max_newton_iterations = profile.max_newton_iterations;
    longrun.max_gmres_iterations = profile.max_gmres_iterations;
    longrun.max_residual_reduction_ratio = get_field(run_info, ...
        'max_residual_reduction_ratio', NaN);
    longrun.threshold_check = struct();
    longrun.progress_log = progress;
    longrun.progress_logger = logger;
    longrun.runtime_cap_seconds = runtime_cap;
    longrun.result = result;
    longrun.diagnostics = profile;
    longrun.pressure_diagnostic_only = true;
    longrun.production_validated = false;
    if isstruct(result) && isfield(result, 'output_path')
        longrun.output_path = string(result.output_path);
    else
        longrun.output_path = "";
    end
end

function tf = cap_reached(t_total, runtime_cap)
    tf = isfinite(runtime_cap) && toc(t_total) >= runtime_cap;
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

function conclusion = choose_conclusion(run_info, check)
    if strcmp(get_field(run_info, 'reason', ''), 'runtime_cap_reached')
        conclusion = "runtime_cap_reached";
    elseif get_field(run_info, 'closure_failure_count', 0) ~= 0 || ...
            any(strcmp(string(check.fail_reasons), "closure_failure_detected"))
        conclusion = "closure_failure_detected";
    elseif get_field(run_info, 'newton_failure_count', 0) ~= 0 || ...
            any(strcmp(string(check.fail_reasons), "newton_failure_detected"))
        conclusion = "newton_failure_detected";
    elseif any(strcmp(string(check.fail_reasons), ...
            "projection_threshold_exceeded"))
        conclusion = "projection_threshold_exceeded";
    elseif any(strcmp(string(check.fail_reasons), ...
            "q_margin_threshold_exceeded"))
        conclusion = "q_margin_threshold_exceeded";
    elseif get_field(run_info, 'success', false) && check.pass
        conclusion = "bounded_long_run_passed";
    else
        conclusion = "unresolved";
    end
end

function progress = append_progress(progress, diag, runtime_elapsed, logger)
    if ~logger.progress_enabled
        return;
    end
    step = get_field(diag, 'step', NaN);
    if step ~= 0 && mod(step, logger.progress_stride) ~= 0
        return;
    end
    rec = struct();
    rec.step = step;
    rec.time = get_field(diag, 'time', NaN);
    rec.runtime_elapsed = runtime_elapsed;
    rec.q_margin_min = get_field(diag, 'q_margin_min', NaN);
    rec.div_after_projection = get_field(diag, 'div_after_projection', NaN);
    rec.newton_iterations = get_field(diag, 'newton_iterations', NaN);
    rec.gmres_iterations = get_field(diag, 'gmres_iterations', NaN);
    rec.closure_max_iter = get_field(diag, 'closure_max_iter', NaN);
    rec.closure_max_grad_norm = get_field(diag, ...
        'closure_max_grad_norm', NaN);
    rec.residual_reduction_ratio = get_field(diag, ...
        'residual_reduction_ratio', NaN);
    progress(end + 1, 1) = rec;
end

function saved = append_saved(saved, state, opts, force)
    if nargin < 4
        force = false;
    end
    if opts.output_stride <= 0 && ~force
        return;
    end
    if force || mod(state.step, opts.output_stride) == 0 || ...
            state.step == opts.num_steps
        light = make_saved_state(state, opts);
        if isempty(saved) || saved(end).step ~= light.step
            saved(end + 1, 1) = light;
        end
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
        'closure_failure_count', 0, ...
        'closure_line_search_failure_count', NaN);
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

function info = summarize_run(success, reason, completed, history, ...
        newton_failures, t_total)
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

function result = failed_result(history, saved)
    result = struct();
    result.final_state = struct();
    result.saved_states_light = saved;
    result.history = history([]);
    result.summary = struct();
end

function value = get_raw_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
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
    s = struct('q_cur', [], 'v_cur', [], 'p_cur', [], 'time', NaN, ...
        'step', NaN);
    if nargin > 0 && isfield(opts, 'save_restart_history') && ...
            opts.save_restart_history
        s.q_prev = [];
        s.v_prev = [];
    end
end
