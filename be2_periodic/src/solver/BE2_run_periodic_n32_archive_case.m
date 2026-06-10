function case32 = BE2_run_periodic_n32_archive_case(opts)
%BE2_RUN_PERIODIC_N32_ARCHIVE_CASE Run or describe a capped n=32 archive case.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    run_manual = logical(get_value(opts, 'run_manual', true));
    if ~run_manual
        case32 = not_run_case(opts);
        return;
    end

    raw = opts;
    raw.Nx = get_value(raw, 'Nx', 32);
    raw.Ny = get_value(raw, 'Ny', 32);
    raw.num_steps = get_value(raw, 'num_steps', 4);
    raw.initial_case = get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.save_lightweight = get_value(raw, 'save_lightweight', true);
    raw.save_restart_history = get_value(raw, 'save_restart_history', true);
    raw.output_stride = get_value(raw, 'output_stride', 1);
    raw.runtime_cap_seconds = get_value(raw, 'runtime_cap_seconds', 900);
    raw.output_basename = get_value(raw, 'output_basename', ...
        'round42_n32_archive_case');

    longrun = BE2_run_periodic_capped_long_smoke(raw);
    case32 = from_longrun(longrun, raw);
    case32.summary_path = write_summary(case32, raw);
end

function case32 = from_longrun(longrun, raw)
    case32 = base_case(raw);
    case32.status = choose_status(longrun);
    case32.success = logical(get_field(longrun, 'success', false));
    case32.reason = string(get_field(longrun, 'reason', 'unknown'));
    case32.conclusion = choose_conclusion(longrun);
    case32.num_steps_completed = get_field(longrun, ...
        'num_steps_completed', 0);
    case32.runtime_total = get_field(longrun, 'runtime_total', NaN);
    case32.max_div_after_projection = get_field(longrun, ...
        'max_div_after_projection', NaN);
    case32.min_q_margin = get_field(longrun, 'min_q_margin', NaN);
    case32.max_closure_iter = get_field(longrun, 'max_closure_iter', NaN);
    case32.max_closure_grad_norm = get_field(longrun, ...
        'max_closure_grad_norm', NaN);
    case32.closure_failure_count = get_field(longrun, ...
        'closure_failure_count', NaN);
    case32.newton_failure_count = get_field(longrun, ...
        'newton_failure_count', NaN);
    case32.max_newton_iterations = get_field(longrun, ...
        'max_newton_iterations', NaN);
    case32.max_gmres_iterations = get_field(longrun, ...
        'max_gmres_iterations', NaN);
    case32.threshold_check = get_field(longrun, 'threshold_check', struct());
    case32.threshold_pass = threshold_pass(case32.threshold_check);
    case32.output_path = string(get_field(longrun, 'output_path', ""));
    case32.longrun = longrun;
end

function case32 = not_run_case(raw)
    case32 = base_case(raw);
    case32.status = "not_run_manual_only";
    case32.success = false;
    case32.reason = "not_run_manual_only";
    case32.conclusion = "unresolved";
    case32.num_steps_completed = 0;
    case32.runtime_total = 0;
    case32.max_div_after_projection = NaN;
    case32.min_q_margin = NaN;
    case32.max_closure_iter = NaN;
    case32.max_closure_grad_norm = NaN;
    case32.closure_failure_count = NaN;
    case32.newton_failure_count = NaN;
    case32.max_newton_iterations = NaN;
    case32.max_gmres_iterations = NaN;
    case32.threshold_check = struct();
    case32.threshold_pass = false;
    case32.output_path = "";
    case32.summary_path = "";
end

function case32 = base_case(raw)
    case32 = struct();
    case32.case_name = "round42_n32_archive_case";
    case32.Nx = get_value(raw, 'Nx', 32);
    case32.Ny = get_value(raw, 'Ny', case32.Nx);
    case32.num_steps_requested = get_value(raw, 'num_steps', 4);
    case32.initial_case = string(get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth"));
    case32.runtime_cap_seconds = get_value(raw, 'runtime_cap_seconds', 900);
    case32.pressure_diagnostic_only = true;
    case32.production_validated = false;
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
    if string(get_field(longrun, 'reason', "")) == "runtime_cap_reached" || ...
            base == "runtime_cap_reached"
        conclusion = "n32_runtime_cap_reached";
    elseif base == "bounded_long_run_passed" && ...
            logical(get_field(longrun, 'success', false))
        conclusion = "n32_bounded_smoke_completed";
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

function path = write_summary(case32, raw)
    solver_opts = BE2_make_periodic_solver_options(raw);
    out_dir = fullfile(solver_opts.export_dir, 'round42');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    path = fullfile(out_dir, 'n32_archive_case_summary.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_run_periodic_n32_archive_case:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 42 N32 Archive Case Summary\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, 'This is a capped bounded archive run, not a ');
    fprintf(fid, 'fully production-validated simulation.\n\n');
    fields = {'status', 'success', 'reason', 'conclusion', ...
        'Nx', 'Ny', 'num_steps_requested', 'num_steps_completed', ...
        'runtime_total', 'max_div_after_projection', 'min_q_margin', ...
        'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_failure_count', 'newton_failure_count', ...
        'max_newton_iterations', 'max_gmres_iterations', ...
        'threshold_pass', 'output_path'};
    for k = 1:numel(fields)
        fprintf(fid, '- `%s`: %s\n', fields{k}, ...
            value_text(get_field(case32, fields{k}, [])));
    end
end

function tf = threshold_pass(check)
    tf = isstruct(check) && isfield(check, 'pass') && logical(check.pass);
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
