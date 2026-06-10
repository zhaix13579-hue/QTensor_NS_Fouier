function case32ext = BE2_run_periodic_n32_capped_extended_case(opts)
%BE2_RUN_PERIODIC_N32_CAPPED_EXTENDED_CASE Round 43 capped n=32 run.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    run_manual = logical(get_value(opts, 'run_manual', true));
    if ~run_manual
        case32ext = not_run_case(opts);
        return;
    end

    raw = opts;
    raw.Nx = get_value(raw, 'Nx', 32);
    raw.Ny = get_value(raw, 'Ny', 32);
    raw.num_steps = get_value(raw, 'num_steps', 8);
    raw.initial_case = get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.save_lightweight = get_value(raw, 'save_lightweight', true);
    raw.save_restart_history = get_value(raw, 'save_restart_history', true);
    raw.output_stride = get_value(raw, 'output_stride', 1);
    raw.runtime_cap_seconds = get_value(raw, 'runtime_cap_seconds', 1200);
    raw.output_basename = get_value(raw, 'output_basename', ...
        'round43_n32_capped_extended');

    longrun = BE2_run_periodic_capped_long_smoke(raw);
    case32ext = from_longrun(longrun, raw);
    case32ext.summary_path = write_summary(case32ext, raw);
end

function out = from_longrun(longrun, raw)
    out = base_case(raw);
    out.status = choose_status(longrun);
    out.success = logical(get_field(longrun, 'success', false));
    out.reason = string(get_field(longrun, 'reason', 'unknown'));
    out.conclusion = choose_conclusion(longrun);
    out.num_steps_completed = get_field(longrun, ...
        'num_steps_completed', 0);
    out.runtime_total = get_field(longrun, 'runtime_total', NaN);
    out.runtime_per_step = runtime_per_step(out.runtime_total, ...
        out.num_steps_completed);
    out.max_div_after_projection = get_field(longrun, ...
        'max_div_after_projection', NaN);
    out.min_q_margin = get_field(longrun, 'min_q_margin', NaN);
    out.max_closure_iter = get_field(longrun, 'max_closure_iter', NaN);
    out.max_closure_grad_norm = get_field(longrun, ...
        'max_closure_grad_norm', NaN);
    out.closure_failure_count = get_field(longrun, ...
        'closure_failure_count', NaN);
    out.newton_failure_count = get_field(longrun, ...
        'newton_failure_count', NaN);
    out.max_newton_iterations = get_field(longrun, ...
        'max_newton_iterations', NaN);
    out.max_gmres_iterations = get_field(longrun, ...
        'max_gmres_iterations', NaN);
    out.max_residual_reduction_ratio = get_field(longrun, ...
        'max_residual_reduction_ratio', NaN);
    out.threshold_check = get_field(longrun, 'threshold_check', struct());
    out.threshold_pass = threshold_pass(out.threshold_check);
    out.output_path = string(get_field(longrun, 'output_path', ""));
    out.longrun = longrun;
end

function out = not_run_case(raw)
    out = base_case(raw);
    out.status = "not_run_manual_only";
    out.success = false;
    out.reason = "not_run_manual_only";
    out.conclusion = "unresolved";
    out.num_steps_completed = 0;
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
    out.max_residual_reduction_ratio = NaN;
    out.threshold_check = struct();
    out.threshold_pass = false;
    out.output_path = "";
    out.summary_path = "";
end

function out = base_case(raw)
    out = struct();
    out.case_name = "round43_n32_capped_extended";
    out.Nx = get_value(raw, 'Nx', 32);
    out.Ny = get_value(raw, 'Ny', out.Nx);
    out.num_steps_requested = get_value(raw, 'num_steps', 8);
    out.initial_case = string(get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth"));
    out.runtime_cap_seconds = get_value(raw, 'runtime_cap_seconds', 1200);
    out.pressure_diagnostic_only = true;
    out.production_validated = false;
end

function status = choose_status(longrun)
    reason = string(get_field(longrun, 'reason', ""));
    if reason == "runtime_cap_reached"
        status = "runtime_cap_reached";
    elseif logical(get_field(longrun, 'success', false))
        status = "completed";
    else
        status = "failed";
    end
end

function conclusion = choose_conclusion(longrun)
    base = string(get_field(longrun, 'conclusion', "unresolved"));
    if base == "runtime_cap_reached"
        conclusion = "n32_runtime_cap_reached";
    elseif base == "bounded_long_run_passed" && ...
            logical(get_field(longrun, 'success', false))
        conclusion = "n32_capped_extended_completed";
    elseif base == "closure_failure_detected"
        conclusion = "n32_closure_failure_detected";
    elseif base == "newton_failure_detected"
        conclusion = "n32_newton_failure_detected";
    elseif base == "projection_threshold_exceeded"
        conclusion = "n32_projection_threshold_exceeded";
    elseif base == "q_margin_threshold_exceeded"
        conclusion = "n32_q_margin_threshold_exceeded";
    elseif base == "unresolved"
        conclusion = "unresolved";
    else
        conclusion = "n32_failed";
    end
end

function path = write_summary(case32ext, raw)
    solver_opts = BE2_make_periodic_solver_options(raw);
    out_dir = fullfile(solver_opts.export_dir, 'round43');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    path = fullfile(out_dir, 'n32_capped_extended_summary.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_run_periodic_n32_capped_extended_case:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 43 N32 Capped Extended Summary\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    write_fields(fid, case32ext);
end

function write_fields(fid, s)
    fields = {'status', 'success', 'reason', 'conclusion', ...
        'Nx', 'Ny', 'num_steps_requested', 'num_steps_completed', ...
        'runtime_total', 'runtime_per_step', ...
        'max_div_after_projection', 'min_q_margin', ...
        'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_failure_count', 'newton_failure_count', ...
        'max_newton_iterations', 'max_gmres_iterations', ...
        'max_residual_reduction_ratio', 'threshold_pass', 'output_path'};
    for k = 1:numel(fields)
        fprintf(fid, '- `%s`: %s\n', fields{k}, ...
            value_text(get_field(s, fields{k}, [])));
    end
end

function tf = threshold_pass(check)
    tf = isstruct(check) && isfield(check, 'pass') && logical(check.pass);
end

function value = runtime_per_step(total, steps)
    if isfinite(total) && isfinite(steps) && steps > 0
        value = total ./ steps;
    else
        value = NaN;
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
