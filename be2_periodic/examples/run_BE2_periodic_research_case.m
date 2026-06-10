function [result, run_info, research] = run_BE2_periodic_research_case(varargin)
%RUN_BE2_PERIODIC_RESEARCH_CASE Run one practical periodic BE2 case.
%   This is a reproducible production-candidate run, not a production
%   validation campaign or a physical-conclusion generator.
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(genpath(fullfile(root, 'src')));

    overrides = parse_overrides(varargin{:});
    raw = default_research_options(root);
    raw = merge_struct(raw, overrides);
    if ~has_value(overrides, 'output_basename')
        raw.output_basename = make_research_basename(raw);
    end
    if ~has_value(overrides, 'history_csv_basename')
        raw.history_csv_basename = [char(raw.output_basename) '_history'];
    end

    opts = BE2_make_periodic_solver_options(raw);
    t_total = tic;
    try
        [result, run_info] = BE2_run_periodic_case(opts);
    catch err
        result = struct();
        run_info = failed_run_info(err, t_total);
    end

    check = BE2_check_periodic_solver_diagnostic_thresholds( ...
        result, run_info, opts);
    research = summarize_research_case(result, run_info, check, opts);
    research.md_path = string(fullfile(opts.output_dir, ...
        [char(opts.output_basename) '_summary.md']));
    research.csv_path = string(fullfile(opts.output_dir, ...
        [char(opts.output_basename) '_summary.csv']));
    write_research_outputs(research);

    fprintf(['research_case=%s success=%d reason=%s completed=%d ' ...
        'summary=%s\n'], char(research.case_name), double(research.success), ...
        char(research.reason), research.num_steps_completed, ...
        char(research.md_path));
end

function raw = default_research_options(root)
    raw = struct();
    raw.Nx = 16;
    raw.Ny = 16;
    raw.dt = 5.0e-4;
    raw.num_steps = 6;
    raw.T = [];
    raw.initial_case = "case_03_mixed_qv_smooth";
    raw.startup_policy = "full_parameter_first_order_startup";
    raw.closure_mode = "production";
    raw.save_lightweight = true;
    raw.output_stride = 1;
    raw.output_dir = fullfile(root, 'reports', 'research_cases');
    raw.record_closure_diagnostics = true;
    raw.save_heavy_closure_blocks = false;
    raw.use_step_local_closure_cache = true;
    raw.use_step_local_derivative_cache = true;
    raw.use_round53_pointwise_closure_blocks = true;
    raw.use_closure_parfor = false;
    raw.closure_parallel_backend = "serial";
    raw.profile_runtime = false;
    raw.use_batch_export = false;
    raw.diagnostic_sampling_stride = 1;
end

function overrides = parse_overrides(varargin)
    if nargin == 0
        overrides = struct();
    elseif nargin == 1 && isstruct(varargin{1})
        overrides = varargin{1};
    elseif mod(nargin, 2) == 0
        overrides = struct();
        for k = 1:2:nargin
            overrides.(char(varargin{k})) = varargin{k + 1};
        end
    else
        error('run_BE2_periodic_research_case:InvalidInputs', ...
            'use a struct or name/value pairs.');
    end
end

function out = merge_struct(base, overrides)
    out = base;
    names = fieldnames(overrides);
    for k = 1:numel(names)
        out.(names{k}) = overrides.(names{k});
    end
end

function tf = has_value(s, name)
    tf = isstruct(s) && isfield(s, name) && ~isempty(s.(name));
end

function name = make_research_basename(raw)
    case_name = char(get_raw_value(raw, 'initial_case', "case"));
    case_token = regexprep(case_name, '[^A-Za-z0-9]+', '_');
    dt_token = strrep(lower(sprintf('%.6g', ...
        get_raw_value(raw, 'dt', NaN))), '.', 'p');
    dt_token = strrep(dt_token, '+', '');
    name = sprintf('research_case_%s_n%d_dt%s_steps%d', case_token, ...
        get_raw_value(raw, 'Nx', NaN), dt_token, ...
        get_raw_value(raw, 'num_steps', NaN));
end

function value = get_raw_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end

function info = failed_run_info(err, t_total)
    info = struct();
    info.success = false;
    info.reason = ['run_error:' err.identifier];
    info.num_steps_completed = 0;
    info.max_residual_reduction_ratio = NaN;
    info.max_div_after_projection = NaN;
    info.min_q_margin = NaN;
    info.max_closure_iter = NaN;
    info.max_closure_grad_norm = NaN;
    info.closure_failure_count = NaN;
    info.newton_failure_count = NaN;
    info.runtime_total = toc(t_total);
    info.failure_detail = err.message;
end

function research = summarize_research_case(result, run_info, check, opts)
    final_state = get_field(result, 'final_state', struct());
    final_q = get_field(final_state, 'q_cur', []);
    final_v = get_field(final_state, 'v_cur', []);
    final_p = get_field(final_state, 'p_cur', []);
    final_state_finite = finite_array(final_q) && finite_array(final_v) && ...
        finite_array(final_p);
    summary = get_field(result, 'summary', struct());
    threshold_pass = logical(get_field(check, 'pass', false));

    research = struct();
    research.case_name = string(opts.output_basename);
    research.status = "production_candidate_periodic_research_case";
    research.success = logical(get_field(run_info, 'success', false)) && ...
        threshold_pass && final_state_finite;
    research.reason = string(get_field(run_info, 'reason', 'unknown'));
    research.conclusion = choose_conclusion(research.success, run_info, check, ...
        final_state_finite);
    research.Nx = opts.Nx;
    research.Ny = opts.Ny;
    research.dt = opts.dt;
    research.num_steps_requested = opts.num_steps;
    research.num_steps_completed = get_field(run_info, ...
        'num_steps_completed', 0);
    research.final_step = get_field(summary, 'final_step', NaN);
    research.final_time = get_field(summary, 'final_time', NaN);
    research.initial_case = string(opts.initial_case);
    research.startup_policy = string(opts.startup_policy);
    research.closure_mode = string(opts.closure_mode);
    research.production_candidate = logical(opts.production_candidate);
    research.production_validated = logical(opts.production_validated);
    research.pressure_diagnostic_only = logical(opts.pressure_diagnostic_only);
    research.uses_finite_difference_jvp = ...
        logical(opts.uses_finite_difference_jvp);
    research.uses_residual_differencing_matvec = ...
        logical(opts.uses_residual_differencing_matvec);
    research.use_step_local_closure_cache = ...
        logical(opts.use_step_local_closure_cache);
    research.use_step_local_derivative_cache = ...
        logical(opts.use_step_local_derivative_cache);
    research.use_round53_pointwise_closure_blocks = ...
        logical(opts.use_round53_pointwise_closure_blocks);
    research.use_closure_parfor = logical(opts.use_closure_parfor);
    research.closure_parallel_backend = string(opts.closure_parallel_backend);
    research.save_lightweight = logical(opts.save_lightweight);
    research.output_stride = opts.output_stride;
    research.record_closure_diagnostics = ...
        logical(opts.record_closure_diagnostics);
    research.save_heavy_closure_blocks = ...
        logical(opts.save_heavy_closure_blocks);
    research.max_residual_reduction_ratio = get_field(run_info, ...
        'max_residual_reduction_ratio', NaN);
    research.max_div_after_projection = get_field(run_info, ...
        'max_div_after_projection', NaN);
    research.min_q_margin = get_field(run_info, 'min_q_margin', NaN);
    research.max_closure_iter = get_field(run_info, 'max_closure_iter', NaN);
    research.max_closure_grad_norm = get_field(run_info, ...
        'max_closure_grad_norm', NaN);
    research.closure_failure_count = get_field(run_info, ...
        'closure_failure_count', NaN);
    research.newton_failure_count = get_field(run_info, ...
        'newton_failure_count', NaN);
    research.runtime_total = get_field(run_info, 'runtime_total', NaN);
    research.threshold_pass = threshold_pass;
    research.threshold_fail_reasons = join_values(get_field(check, ...
        'fail_reasons', {}));
    research.threshold_warnings = join_values(get_field(check, ...
        'warnings', {}));
    research.max_abs_pressure_mean = get_field(check, ...
        'max_abs_pressure_mean', NaN);
    research.final_state_finite = final_state_finite;
    research.final_q_l2 = array_l2(final_q);
    research.final_v_l2 = array_l2(final_v);
    research.final_p_l2 = array_l2(final_p);
    research.final_pressure_mean = array_mean(final_p);
    research.output_path = string(get_field(result, 'output_path', ""));
end

function conclusion = choose_conclusion(success, run_info, check, final_state_finite)
    reasons = string(get_field(check, 'fail_reasons', {}));
    if success
        conclusion = "research_case_completed_with_thresholds";
    elseif any(strcmp(reasons, "closure_failure_detected"))
        conclusion = "closure_failure_detected";
    elseif any(strcmp(reasons, "newton_failure_detected"))
        conclusion = "newton_failure_detected";
    elseif any(strcmp(reasons, "projection_threshold_exceeded"))
        conclusion = "projection_threshold_exceeded";
    elseif any(strcmp(reasons, "q_margin_threshold_exceeded"))
        conclusion = "q_margin_threshold_exceeded";
    elseif ~final_state_finite
        conclusion = "nonfinite_final_state";
    elseif ~logical(get_field(run_info, 'success', false))
        conclusion = "solver_reported_failure";
    else
        conclusion = "threshold_check_failed";
    end
end

function write_research_outputs(research)
    out_dir = fileparts(char(research.md_path));
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    T = struct2table(research, 'AsArray', true);
    writetable(T, char(research.csv_path));
    write_markdown_summary(research);
end

function write_markdown_summary(research)
    fid = fopen(char(research.md_path), 'w');
    if fid < 0
        error('run_BE2_periodic_research_case:WriteFailed', ...
            'could not write %s.', char(research.md_path));
    end
    cleanup = onCleanup(@() fclose(fid));

    fprintf(fid, '# Periodic BE2 Research Case\n\n');
    fprintf(fid, 'This is one production-candidate periodic BE2 run. ');
    fprintf(fid, 'It is not a fully production-validated solver claim.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');

    fprintf(fid, '## Run\n\n');
    write_key_values(fid, research, {'case_name', 'success', 'reason', ...
        'conclusion', 'Nx', 'Ny', 'dt', 'num_steps_requested', ...
        'num_steps_completed', 'final_step', 'final_time', ...
        'initial_case', 'startup_policy', 'closure_mode'});

    fprintf(fid, '\n## Diagnostics\n\n');
    write_key_values(fid, research, {'max_residual_reduction_ratio', ...
        'max_div_after_projection', 'min_q_margin', 'max_closure_iter', ...
        'max_closure_grad_norm', 'closure_failure_count', ...
        'newton_failure_count', 'runtime_total', 'threshold_pass', ...
        'threshold_fail_reasons', 'threshold_warnings', ...
        'max_abs_pressure_mean', 'final_state_finite', 'final_q_l2', ...
        'final_v_l2', 'final_p_l2', 'final_pressure_mean'});

    fprintf(fid, '\n## Flags\n\n');
    write_key_values(fid, research, {'production_candidate', ...
        'production_validated', 'pressure_diagnostic_only', ...
        'uses_finite_difference_jvp', ...
        'uses_residual_differencing_matvec', ...
        'use_step_local_closure_cache', ...
        'use_step_local_derivative_cache', ...
        'use_round53_pointwise_closure_blocks', ...
        'use_closure_parfor', 'closure_parallel_backend', ...
        'save_lightweight', 'output_stride', ...
        'record_closure_diagnostics', 'save_heavy_closure_blocks'});

    fprintf(fid, '\n## Artifacts\n\n');
    write_key_values(fid, research, {'output_path', 'md_path', 'csv_path'});

    fprintf(fid, '\n## Non-Claims\n\n');
    fprintf(fid, '- fully production-validated solver\n');
    fprintf(fid, '- pressure second-order accuracy\n');
    fprintf(fid, '- Dirichlet/LGL second-order solver completion\n');
    fprintf(fid, '- all-parameter-regime validation\n');
    fprintf(fid, '- large-grid long-time validation\n');
    fprintf(fid, '- benchmark-stable speedup from Round 53 pointwise blocks\n');
end

function write_key_values(fid, s, fields)
    for k = 1:numel(fields)
        name = fields{k};
        if isfield(s, name)
            fprintf(fid, '- `%s`: %s\n', name, value_to_text(s.(name)));
        end
    end
end

function text = value_to_text(value)
    if islogical(value)
        if isscalar(value)
            text = ternary(value, 'true', 'false');
        else
            text = mat2str(value);
        end
    elseif isnumeric(value)
        if isscalar(value)
            text = sprintf('%.16g', value);
        else
            text = mat2str(value, 8);
        end
    elseif isstring(value)
        text = char(value);
    elseif ischar(value)
        text = value;
    else
        text = '<unsupported>';
    end
end

function out = ternary(condition, a, b)
    if condition
        out = a;
    else
        out = b;
    end
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end

function tf = finite_array(x)
    tf = ~isempty(x) && all(isfinite(x(:)));
end

function value = array_l2(x)
    if isempty(x) || ~all(isfinite(x(:)))
        value = NaN;
    else
        value = norm(x(:), 2);
    end
end

function value = array_mean(x)
    if isempty(x) || ~all(isfinite(x(:)))
        value = NaN;
    else
        value = mean(x(:));
    end
end

function text = join_values(values)
    if isempty(values)
        text = "";
    else
        text = strjoin(string(values(:)).', ';');
    end
end
