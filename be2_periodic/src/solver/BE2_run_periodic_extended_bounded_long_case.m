function long2 = BE2_run_periodic_extended_bounded_long_case(opts)
%BE2_RUN_PERIODIC_EXTENDED_BOUNDED_LONG_CASE Extended capped long-run wrapper.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    raw = opts;
    raw.Nx = get_value(raw, 'Nx', 8);
    raw.Ny = get_value(raw, 'Ny', 8);
    raw.num_steps = get_value(raw, 'num_steps', 32);
    raw.initial_case = get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.save_lightweight = get_value(raw, 'save_lightweight', true);
    raw.save_restart_history = get_value(raw, 'save_restart_history', true);
    raw.output_stride = get_value(raw, 'output_stride', 4);
    raw.runtime_cap_seconds = get_value(raw, 'runtime_cap_seconds', 600);
    raw.output_basename = get_value(raw, 'output_basename', ...
        'round42_extended_bounded_long');

    longrun = BE2_run_periodic_capped_long_smoke(raw);
    long2 = longrun;
    long2.case_name = "round42_extended_bounded_long";
    long2.Nx = raw.Nx;
    long2.Ny = raw.Ny;
    long2.num_steps_requested = raw.num_steps;
    long2.conclusion = choose_conclusion(longrun);
    long2.threshold_pass = isstruct(longrun.threshold_check) && ...
        isfield(longrun.threshold_check, 'pass') && ...
        logical(longrun.threshold_check.pass);
    long2.pressure_diagnostic_only = true;
    long2.production_validated = false;
    long2.summary_path = write_summary(long2, raw);
end

function conclusion = choose_conclusion(longrun)
    base = string(get_field(longrun, 'conclusion', "unresolved"));
    if base == "bounded_long_run_passed" && ...
            logical(get_field(longrun, 'success', false))
        conclusion = "extended_bounded_long_run_passed";
    elseif base == "runtime_cap_reached"
        conclusion = "runtime_cap_reached";
    elseif base == "closure_failure_detected"
        conclusion = "closure_failure_detected";
    elseif base == "newton_failure_detected"
        conclusion = "newton_failure_detected";
    elseif base == "projection_threshold_exceeded"
        conclusion = "projection_threshold_exceeded";
    elseif base == "q_margin_threshold_exceeded"
        conclusion = "q_margin_threshold_exceeded";
    else
        conclusion = "unresolved";
    end
end

function path = write_summary(long2, raw)
    solver_opts = BE2_make_periodic_solver_options(raw);
    out_dir = fullfile(solver_opts.export_dir, 'round42');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    path = fullfile(out_dir, 'extended_bounded_long_summary.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_run_periodic_extended_bounded_long_case:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 42 Extended Bounded Long-Run Summary\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, 'This is a capped bounded archive run, not a ');
    fprintf(fid, 'fully production-validated simulation.\n\n');
    fields = {'success', 'reason', 'conclusion', ...
        'Nx', 'Ny', 'num_steps_requested', 'num_steps_completed', ...
        'runtime_total', 'max_div_after_projection', 'min_q_margin', ...
        'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_failure_count', 'newton_failure_count', ...
        'max_newton_iterations', 'max_gmres_iterations', ...
        'max_residual_reduction_ratio', 'threshold_pass'};
    for k = 1:numel(fields)
        fprintf(fid, '- `%s`: %s\n', fields{k}, ...
            value_text(get_field(long2, fields{k}, [])));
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
