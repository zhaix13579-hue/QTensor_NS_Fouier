function resumable = BE2_run_periodic_n32_resumable_long_case(opts)
%BE2_RUN_PERIODIC_N32_RESUMABLE_LONG_CASE Segmented n32 bounded run.
    t_total = tic;
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    run_manual = logical(get_value(opts, 'run_manual', true));
    if ~run_manual
        resumable = not_run_case(opts);
        return;
    end

    raw = opts;
    raw.Nx = get_value(raw, 'Nx', 32);
    raw.Ny = get_value(raw, 'Ny', raw.Nx);
    raw.total_steps = get_value(raw, 'total_steps', 16);
    raw.segment_steps = get_value(raw, 'segment_steps', 4);
    raw.initial_case = get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.save_lightweight = get_value(raw, 'save_lightweight', true);
    raw.save_restart_history = get_value(raw, 'save_restart_history', true);
    raw.output_stride = get_value(raw, 'output_stride', 1);
    raw.runtime_cap_seconds_per_segment = get_value(raw, ...
        'runtime_cap_seconds_per_segment', 900);
    raw.output_basename = get_value(raw, 'output_basename', ...
        'round44_n32_resumable_long');
    validate_segments(raw.total_steps, raw.segment_steps);

    base_raw = raw;
    base_raw.num_steps = min(raw.segment_steps, raw.total_steps);
    base_raw.T = [];
    base_raw.runtime_cap_seconds = raw.runtime_cap_seconds_per_segment;
    base_raw.output_basename = sprintf('%s_segment_%02d', ...
        char(raw.output_basename), 1);

    first = BE2_run_periodic_capped_long_smoke(base_raw);
    segment_success = logical(get_field(first, 'success', false));
    segment_reasons = string(get_field(first, 'reason', 'unknown'));
    segment_runtimes = get_field(first, 'runtime_total', NaN);
    output_paths = string(get_field(first, 'output_path', ""));
    result = get_field(first, 'result', struct());
    current_path = char(output_paths(end));
    current_step = final_step(result);
    segment_count = 1;
    status_reason = char(segment_reasons(end));

    while segment_success(end) && current_step < raw.total_steps
        if isempty(current_path) || exist(current_path, 'file') ~= 2
            segment_success(end + 1, 1) = false; %#ok<AGROW>
            segment_reasons(end + 1, 1) = "missing_restart_artifact"; %#ok<AGROW>
            status_reason = 'missing_restart_artifact';
            break;
        end
        segment_count = segment_count + 1;
        steps_now = min(raw.segment_steps, raw.total_steps - current_step);
        restart_opts = raw;
        restart_opts.num_steps = steps_now;
        restart_opts.T = [];
        restart_opts.save_lightweight = false;
        restart_opts.save_restart_history = true;
        t_segment = tic;
        [result, info] = BE2_restart_periodic_case_from_lightweight( ...
            current_path, restart_opts);
        segment_elapsed = toc(t_segment);
        current_step = final_step(result);
        segment_success(end + 1, 1) = logical(info.success); %#ok<AGROW>
        segment_reasons(end + 1, 1) = string(info.reason); %#ok<AGROW>
        segment_runtimes(end + 1, 1) = segment_elapsed; %#ok<AGROW>
        status_reason = info.reason;

        save_opts = BE2_make_periodic_solver_options(raw);
        save_opts.num_steps = current_step;
        save_opts.T = [];
        save_opts.save_restart_history = true;
        save_opts.output_stride = raw.output_stride;
        save_opts.output_basename = sprintf('%s_segment_%02d', ...
            char(raw.output_basename), segment_count);
        current_path = BE2_save_periodic_run_lightweight(result, save_opts);
        output_paths(end + 1, 1) = string(current_path); %#ok<AGROW>

        if segment_elapsed >= raw.runtime_cap_seconds_per_segment && ...
                current_step < raw.total_steps
            status_reason = 'runtime_cap_reached';
            segment_reasons(end) = "runtime_cap_reached";
            segment_success(end) = false;
            break;
        end
    end

    summary = BE2_periodic_solver_summary(get_field(result, 'history', []));
    run_info = summarize_segments(all(segment_success), status_reason, ...
        current_step, summary, segment_reasons, t_total);
    check = BE2_check_periodic_solver_diagnostic_thresholds(result, ...
        run_info, raw);
    resumable = package_resumable(raw, run_info, check, segment_success, ...
        segment_reasons, segment_runtimes, output_paths, summary, result);
    resumable.summary_paths = write_resumable_exports(resumable, raw);
end

function resumable = package_resumable(raw, run_info, check, flags, reasons, ...
        runtimes, output_paths, summary, result)
    resumable = struct();
    resumable.case_name = string(raw.output_basename);
    resumable.success = logical(run_info.success) && check.pass;
    resumable.reason = string(run_info.reason);
    resumable.Nx = raw.Nx;
    resumable.Ny = raw.Ny;
    resumable.total_steps_requested = raw.total_steps;
    resumable.total_steps_completed = run_info.num_steps_completed;
    resumable.segment_count = numel(flags);
    resumable.segment_success_flags = flags(:);
    resumable.segment_reasons = reasons(:);
    resumable.segment_runtimes = runtimes(:);
    resumable.runtime_total = run_info.runtime_total;
    resumable.runtime_per_step = runtime_per_step(resumable.runtime_total, ...
        resumable.total_steps_completed);
    resumable.max_div_after_projection = get_field(run_info, ...
        'max_div_after_projection', NaN);
    resumable.min_q_margin = get_field(run_info, 'min_q_margin', NaN);
    resumable.max_closure_iter = get_field(run_info, ...
        'max_closure_iter', NaN);
    resumable.max_closure_grad_norm = get_field(run_info, ...
        'max_closure_grad_norm', NaN);
    resumable.closure_failure_count = get_field(run_info, ...
        'closure_failure_count', NaN);
    resumable.newton_failure_count = get_field(run_info, ...
        'newton_failure_count', NaN);
    resumable.max_newton_iterations = max_history_field( ...
        get_field(result, 'history', []), 'newton_iterations');
    resumable.max_gmres_iterations = max_history_field( ...
        get_field(result, 'history', []), 'gmres_iterations');
    resumable.output_paths = output_paths(:);
    resumable.threshold_check = check;
    resumable.threshold_pass = check.pass;
    resumable.conclusion = choose_conclusion(resumable, check);
    resumable.summary = summary;
    resumable.pressure_diagnostic_only = true;
    resumable.production_validated = false;
    resumable.profiling_note = ...
        "segmented restart infrastructure; not long-time validation";
end

function paths = write_resumable_exports(resumable, raw)
    opts = BE2_make_periodic_solver_options(raw);
    out_dir = fullfile(opts.export_dir, 'round44');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    paths = struct();
    paths.csv = fullfile(out_dir, 'n32_resumable_summary.csv');
    paths.md = fullfile(out_dir, 'n32_resumable_summary.md');
    fields = summary_fields();
    write_csv(paths.csv, resumable, fields);
    fid = fopen(paths.md, 'w');
    if fid < 0
        error('BE2_run_periodic_n32_resumable_long_case:OpenFailed', ...
            'could not open %s.', paths.md);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 44 N32 Resumable Summary\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, 'No heavy closure blocks, dense JVP matrices, or Krylov ');
    fprintf(fid, 'vectors are exported.\n\n');
    write_fields(fid, resumable, fields);
    fprintf(fid, '\n## Segment Reasons\n\n');
    for k = 1:numel(resumable.segment_reasons)
        fprintf(fid, '- segment %d: `%s`, success=%d, runtime=%.16g\n', ...
            k, char(resumable.segment_reasons(k)), ...
            double(resumable.segment_success_flags(k)), ...
            double(resumable.segment_runtimes(k)));
    end
end

function fields = summary_fields()
    fields = {'case_name', 'Nx', 'Ny', 'total_steps_requested', ...
        'total_steps_completed', 'segment_count', 'success', 'reason', ...
        'conclusion', 'runtime_total', 'runtime_per_step', ...
        'max_div_after_projection', 'min_q_margin', 'max_closure_iter', ...
        'max_closure_grad_norm', 'closure_failure_count', ...
        'newton_failure_count', 'max_newton_iterations', ...
        'max_gmres_iterations', 'threshold_pass', ...
        'pressure_diagnostic_only', 'production_validated'};
end

function run_info = summarize_segments(success, reason, completed, summary, ...
        reasons, t_total)
    run_info = struct();
    run_info.success = logical(success);
    run_info.reason = char(reason);
    run_info.num_steps_completed = completed;
    run_info.max_residual_reduction_ratio = get_field(summary, ...
        'max_residual_reduction_ratio', NaN);
    run_info.max_div_after_projection = get_field(summary, ...
        'max_div_after_projection', NaN);
    run_info.min_q_margin = get_field(summary, 'min_q_margin', NaN);
    run_info.max_closure_iter = get_field(summary, 'max_closure_iter', NaN);
    run_info.max_closure_grad_norm = get_field(summary, ...
        'max_closure_grad_norm', NaN);
    run_info.closure_failure_count = get_field(summary, ...
        'closure_failure_count', NaN);
    run_info.newton_failure_count = double(sum(contains(string(reasons), ...
        "newton_failure")));
    run_info.runtime_total = toc(t_total);
end

function conclusion = choose_conclusion(s, check)
    reason = string(s.reason);
    if reason == "runtime_cap_reached"
        conclusion = "n32_resumable_runtime_cap_reached";
    elseif any(~s.segment_success_flags) || reason == "missing_restart_artifact"
        conclusion = "n32_resumable_segment_failed";
    elseif any(strcmp(string(check.fail_reasons), ...
            "closure_failure_detected"))
        conclusion = "n32_resumable_closure_failure_detected";
    elseif any(strcmp(string(check.fail_reasons), ...
            "newton_failure_detected"))
        conclusion = "n32_resumable_newton_failure_detected";
    elseif any(strcmp(string(check.fail_reasons), ...
            "projection_threshold_exceeded"))
        conclusion = "n32_resumable_projection_threshold_exceeded";
    elseif any(strcmp(string(check.fail_reasons), ...
            "q_margin_threshold_exceeded"))
        conclusion = "n32_resumable_q_margin_threshold_exceeded";
    elseif s.total_steps_completed >= s.total_steps_requested && ...
            check.pass && s.success
        conclusion = "n32_resumable_long_run_completed";
    else
        conclusion = "unresolved";
    end
end

function out = not_run_case(raw)
    out = struct();
    out.case_name = "round44_n32_resumable_long";
    out.success = false;
    out.reason = "not_run_manual_only";
    out.Nx = get_value(raw, 'Nx', 32);
    out.Ny = get_value(raw, 'Ny', out.Nx);
    out.total_steps_requested = get_value(raw, 'total_steps', 16);
    out.total_steps_completed = 0;
    out.segment_count = 0;
    out.segment_success_flags = false(0, 1);
    out.segment_reasons = strings(0, 1);
    out.segment_runtimes = zeros(0, 1);
    out.runtime_total = 0;
    out.runtime_per_step = NaN;
    out.max_div_after_projection = NaN;
    out.min_q_margin = NaN;
    out.max_closure_iter = NaN;
    out.max_closure_grad_norm = NaN;
    out.closure_failure_count = NaN;
    out.newton_failure_count = NaN;
    out.max_newton_iterations = NaN;
    out.max_gmres_iterations = NaN;
    out.output_paths = strings(0, 1);
    out.threshold_check = struct('pass', false);
    out.threshold_pass = false;
    out.conclusion = "unresolved";
    out.pressure_diagnostic_only = true;
    out.production_validated = false;
end

function validate_segments(total_steps, segment_steps)
    if total_steps <= 0 || segment_steps <= 0
        error('BE2_run_periodic_n32_resumable_long_case:BadSegments', ...
            'total_steps and segment_steps must be positive.');
    end
end

function step = final_step(result)
    if isstruct(result) && isfield(result, 'final_state') && ...
            isfield(result.final_state, 'step')
        step = result.final_state.step;
    else
        step = 0;
    end
end

function value = max_history_field(history, name)
    if isempty(history) || ~isstruct(history) || ~isfield(history, name)
        value = NaN;
        return;
    end
    values = [history.(name)];
    values = values(isfinite(values));
    if isempty(values)
        value = NaN;
    else
        value = max(values);
    end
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
        error('BE2_run_periodic_n32_resumable_long_case:OpenFailed', ...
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

function out = csv_value(value)
    if isnumeric(value) || islogical(value)
        if isscalar(value)
            out = sprintf('%.16g', double(value));
        else
            out = ['"' mat2str(double(value(:))') '"'];
        end
    elseif isstring(value) || ischar(value)
        out = ['"' strrep(join_text(value, ';'), '"', '""') '"'];
    else
        out = '""';
    end
end

function out = value_text(value)
    if isnumeric(value) || islogical(value)
        if isscalar(value)
            out = sprintf('%.16g', double(value));
        else
            out = mat2str(double(value(:))', 8);
        end
    elseif isstring(value) || ischar(value)
        out = join_text(value, '; ');
    else
        out = '';
    end
end

function text = join_text(value, delimiter)
    text = strjoin(cellstr(string(value(:))), delimiter);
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
