function profile = BE2_run_periodic_profiled_case(opts)
%BE2_RUN_PERIODIC_PROFILED_CASE Run a bounded case with passive timing.
    t_wall = tic;
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    raw = opts;
    raw.Nx = get_value(raw, 'Nx', 16);
    raw.Ny = get_value(raw, 'Ny', raw.Nx);
    raw.num_steps = get_value(raw, 'num_steps', 8);
    raw.T = [];
    raw.initial_case = get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.profile_runtime = get_value(raw, 'profile_runtime', true);
    raw.save_lightweight = get_value(raw, 'save_lightweight', true);
    raw.save_restart_history = get_value(raw, 'save_restart_history', true);
    raw.output_stride = get_value(raw, 'output_stride', 2);
    raw.runtime_cap_seconds = get_value(raw, 'runtime_cap_seconds', 600);
    raw.output_basename = get_value(raw, 'output_basename', ...
        'round44_profiled_n16_case');
    opts = BE2_make_periodic_solver_options(raw);

    timer = BE2_periodic_runtime_timer(opts);
    timer = BE2_periodic_runtime_timer(timer, 'start', 'run_total');
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    history = repmat(empty_diag(), opts.num_steps + 1, 1);
    saved = repmat(empty_state_light(opts), 0, 1);
    completed = 0;
    success = true;
    reason = 'completed';
    newton_failure_count = 0;

    try
        state = BE2_make_periodic_initial_state(ops, params, opts);
    catch err
        result = failed_result(saved, history);
        run_info = failed_run_info('initial_state_failure', completed, t_wall);
        profile = package_profile(result, run_info, opts, timer, raw, ...
            "unresolved");
        profile.failure_detail = err.message;
        return;
    end

    q0_margin = BE2_q_margin_diagnostics(state.q_cur, opts);
    history(1) = initial_diag(state, q0_margin, ops);
    saved = append_saved(saved, state, opts, false);
    if cap_reached(t_wall, raw.runtime_cap_seconds)
        success = false;
        reason = 'runtime_cap_reached';
    end

    if success
        timer = BE2_periodic_runtime_timer(timer, 'start', 'startup_total');
        [state, startup_info] = BE2_step1_full_parameter_startup_periodic( ...
            state, ops, params, opts);
        timer = BE2_periodic_runtime_timer(timer, 'stop', 'startup_total');
        completed = 1;
        startup_step = startup_to_step_info(startup_info, ...
            timer.elapsed.startup_total);
        [history(2), timer] = collect_profiled_diag(state, startup_step, ...
            opts, timer);
        saved = append_saved(saved, state, opts, false);
        if ~startup_info.converged && opts.stop_on_newton_failure
            success = false;
            reason = ['startup_failure:' startup_info.reason];
            newton_failure_count = 1;
        elseif cap_reached(t_wall, raw.runtime_cap_seconds) && ...
                completed < opts.num_steps
            success = false;
            reason = 'runtime_cap_reached';
        end
    end

    while success && completed < opts.num_steps
        [state_next, step_info] = BE2_periodic_profiled_step_wrapper( ...
            state, ops, params, opts);
        completed = completed + 1;
        timer = add_step_timing(timer, step_info);
        [history(completed + 1), timer] = collect_profiled_diag( ...
            state_next, step_info, opts, timer);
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
        if success && cap_reached(t_wall, raw.runtime_cap_seconds) && ...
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
        newton_failure_count, t_wall);
    result.summary.run_info = run_info;
    if opts.save_lightweight
        timer = BE2_periodic_runtime_timer(timer, 'start', 'export_total');
        result.output_path = BE2_save_periodic_run_lightweight(result, opts);
        timer = BE2_periodic_runtime_timer(timer, 'stop', 'export_total');
    end
    timer = BE2_periodic_runtime_timer(timer, 'stop', 'run_total');
    timer = BE2_periodic_runtime_timer(timer, 'finalize');

    check = BE2_check_periodic_solver_diagnostic_thresholds(result, ...
        run_info, opts);
    conclusion = choose_conclusion(run_info, check);
    profile = package_profile(result, run_info, opts, timer, raw, conclusion);
    profile.threshold_check = check;
    profile.summary_paths = write_profile_exports(profile, opts);
end

function profile = package_profile(result, run_info, opts, timer, raw, conclusion)
    runtime_total = get_field(run_info, 'runtime_total', NaN);
    completed = get_field(run_info, 'num_steps_completed', 0);
    diag_profile = BE2_periodic_runtime_profile_summary(result, opts);
    profile = struct();
    profile.case_name = string(get_value(raw, 'output_basename', ...
        'round44_profiled_case'));
    profile.success = logical(get_field(run_info, 'success', false));
    profile.reason = string(get_field(run_info, 'reason', 'unknown'));
    profile.conclusion = string(conclusion);
    profile.Nx = opts.Nx;
    profile.Ny = opts.Ny;
    profile.num_steps_requested = opts.num_steps;
    profile.num_steps_completed = completed;
    profile.runtime_total = runtime_total;
    profile.runtime_per_step = runtime_per_step(runtime_total, completed);
    profile.timing_by_stage = timer.elapsed;
    profile.timing_fraction_by_stage = get_field(timer, 'fractions', struct());
    profile.max_closure_iter = diag_profile.max_closure_iter;
    profile.max_closure_grad_norm = diag_profile.max_closure_grad_norm;
    profile.mean_newton_iterations = diag_profile.mean_newton_iterations;
    profile.mean_gmres_iterations = diag_profile.mean_gmres_iterations;
    profile.max_gmres_iterations = diag_profile.max_gmres_iterations;
    profile.max_div_after_projection = get_field(run_info, ...
        'max_div_after_projection', NaN);
    profile.min_q_margin = get_field(run_info, 'min_q_margin', NaN);
    profile.closure_failure_count = get_field(run_info, ...
        'closure_failure_count', NaN);
    profile.newton_failure_count = get_field(run_info, ...
        'newton_failure_count', NaN);
    profile.hotspot_summary = hotspot_summary(profile);
    profile.profile_runtime = opts.profile_runtime;
    profile.pressure_diagnostic_only = true;
    profile.production_validated = false;
    profile.profiling_limitations = ...
        "outer wrapper timing; fine closure/GMRES/JVP split is approximate";
    profile.result = result;
    profile.output_path = string(get_field(result, 'output_path', ""));
end

function paths = write_profile_exports(profile, opts)
    out_dir = fullfile(opts.export_dir, 'round44');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    paths = struct();
    paths.csv = fullfile(out_dir, 'profiled_runtime_summary.csv');
    paths.md = fullfile(out_dir, 'profiled_runtime_summary.md');
    fields = summary_fields();
    write_csv(paths.csv, profile, fields);
    fid = fopen(paths.md, 'w');
    if fid < 0
        error('BE2_run_periodic_profiled_case:OpenFailed', ...
            'could not open %s.', paths.md);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 44 Profiled Runtime Summary\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, 'No heavy closure blocks, dense JVP matrices, or Krylov ');
    fprintf(fid, 'vectors are exported.\n\n');
    fprintf(fid, 'Profiling limitation: %s.\n\n', ...
        char(profile.profiling_limitations));
    write_fields(fid, profile, fields);
    fprintf(fid, '\n## Timing By Stage\n\n');
    write_stage_fields(fid, profile.timing_by_stage);
    fprintf(fid, '\n## Timing Fraction By Stage\n\n');
    write_stage_fields(fid, profile.timing_fraction_by_stage);
end

function fields = summary_fields()
    fields = {'case_name', 'Nx', 'Ny', 'num_steps_requested', ...
        'num_steps_completed', 'success', 'reason', 'conclusion', ...
        'runtime_total', 'runtime_per_step', 'max_div_after_projection', ...
        'min_q_margin', 'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_failure_count', 'newton_failure_count', ...
        'mean_newton_iterations', 'mean_gmres_iterations', ...
        'max_gmres_iterations', 'profile_runtime', ...
        'pressure_diagnostic_only', 'production_validated'};
end

function [diag, timer] = collect_profiled_diag(state, step_info, opts, timer)
    timer = BE2_periodic_runtime_timer(timer, 'start', 'diagnostics_total');
    diag = BE2_collect_step_diagnostics(state, step_info, opts);
    timer = BE2_periodic_runtime_timer(timer, 'stop', 'diagnostics_total');
end

function timer = add_step_timing(timer, step_info)
    timing = get_field(step_info, 'timing', struct());
    if isstruct(timing)
        names = fieldnames(timing);
        for k = 1:numel(names)
            if isfield(timer.elapsed, names{k}) && isfinite(timing.(names{k}))
                timer = BE2_periodic_runtime_timer(timer, 'add', ...
                    names{k}, timing.(names{k}));
            end
        end
    end
end

function step = startup_to_step_info(info, runtime)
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
    step.runtime = runtime;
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
    diag.div_after_projection = norm(BE2_periodic_divergence( ...
        state0.v_cur, ops), 2);
    diag.pressure_mean = mean(state0.p_cur(:));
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
    reason = string(get_field(run_info, 'reason', ""));
    if reason == "runtime_cap_reached"
        conclusion = "profiled_runtime_cap_reached";
    elseif any(strcmp(string(check.fail_reasons), ...
            "closure_failure_detected"))
        conclusion = "profiled_closure_failure_detected";
    elseif any(strcmp(string(check.fail_reasons), ...
            "newton_failure_detected"))
        conclusion = "profiled_newton_failure_detected";
    elseif get_field(run_info, 'success', false) && check.pass
        conclusion = "profiled_case_completed";
    else
        conclusion = "unresolved";
    end
end

function info = summarize_run(success, reason, completed, history, ...
        newton_failures, t_wall)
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
    info.runtime_total = toc(t_wall);
end

function info = failed_run_info(reason, completed, t_wall)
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
    info.runtime_total = toc(t_wall);
end

function result = failed_result(saved, history)
    result = struct();
    result.final_state = struct();
    result.saved_states_light = saved;
    result.history = history([]);
    result.summary = struct();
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
    if opts.save_restart_history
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
    s = struct('q_cur', [], 'v_cur', [], 'p_cur', [], 'time', NaN, ...
        'step', NaN);
    if opts.save_restart_history
        s.q_prev = [];
        s.v_prev = [];
    end
end

function text = hotspot_summary(profile)
    timing = profile.timing_by_stage;
    if isstruct(timing) && isfield(timing, 'step_total') && ...
            isfinite(timing.step_total)
        text = "step_total dominates available outer-wrapper timing";
    else
        text = "runtime profile generated with limited stage detail";
    end
end

function tf = cap_reached(t_wall, cap_seconds)
    tf = isfinite(cap_seconds) && toc(t_wall) >= cap_seconds;
end

function value = runtime_per_step(total, steps)
    if isfinite(total) && isfinite(steps) && steps > 0
        value = total ./ steps;
    else
        value = NaN;
    end
end

function write_csv(path, s, fields)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_run_periodic_profiled_case:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%s\n', strjoin(fields, ','));
    values = cell(1, numel(fields));
    for k = 1:numel(fields)
        values{k} = csv_value(get_field(s, fields{k}, []));
    end
    fprintf(fid, '%s\n', strjoin(values, ','));
end

function write_fields(fid, s, fields)
    for k = 1:numel(fields)
        fprintf(fid, '- `%s`: %s\n', fields{k}, ...
            value_text(get_field(s, fields{k}, [])));
    end
end

function write_stage_fields(fid, s)
    if ~isstruct(s)
        return;
    end
    names = fieldnames(s);
    for k = 1:numel(names)
        fprintf(fid, '- `%s`: %s\n', names{k}, value_text(s.(names{k})));
    end
end

function out = csv_value(value)
    if isnumeric(value) || islogical(value)
        if isscalar(value)
            out = sprintf('%.16g', double(value));
        else
            out = ['"' mat2str(value) '"'];
        end
    elseif isstring(value) || ischar(value)
        out = ['"' strrep(char(value), '"', '""') '"'];
    else
        out = '""';
    end
end

function out = value_text(value)
    if isnumeric(value) || islogical(value)
        if isscalar(value)
            out = sprintf('%.16g', double(value));
        else
            out = mat2str(value, 8);
        end
    elseif isstring(value) || ischar(value)
        out = char(value);
    else
        out = '';
    end
end

function value = get_value(s, name, default_value)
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
