function exports = BE2_export_periodic_long_run_summary(longrun_or_matrix, opts)
%BE2_EXPORT_PERIODIC_LONG_RUN_SUMMARY Export Round 41 long-run diagnostics.
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    solver_opts = BE2_make_periodic_solver_options(opts);
    export_dir = fullfile(solver_opts.export_dir, 'long_run');
    if exist(export_dir, 'dir') ~= 7
        mkdir(export_dir);
    end
    longrun = get_field(longrun_or_matrix, 'longrun', longrun_or_matrix);
    if isfield(longrun_or_matrix, 'matrix')
        matrix = longrun_or_matrix.matrix;
    elseif isfield(longrun_or_matrix, 'case_table')
        matrix = longrun_or_matrix;
    else
        matrix = struct('case_table', repmat(struct(), 0, 1));
    end

    exports = struct();
    exports.export_dir = export_dir;
    exports.long_run_summary_csv_path = fullfile(export_dir, ...
        'long_run_summary.csv');
    exports.long_run_summary_md_path = fullfile(export_dir, ...
        'long_run_summary.md');
    exports.long_run_diagnostics_csv_path = fullfile(export_dir, ...
        'long_run_diagnostics.csv');
    exports.stress_matrix_summary_csv_path = fullfile(export_dir, ...
        'stress_matrix_summary.csv');
    exports.stress_matrix_summary_md_path = fullfile(export_dir, ...
        'stress_matrix_summary.md');
    exports.pressure_diagnostic_only = true;
    exports.saved_heavy_blocks = false;

    write_longrun_summary_csv(exports.long_run_summary_csv_path, longrun);
    write_longrun_summary_md(exports.long_run_summary_md_path, longrun);
    write_diagnostics_csv(exports.long_run_diagnostics_csv_path, longrun);
    write_stress_matrix_csv(exports.stress_matrix_summary_csv_path, matrix);
    write_stress_matrix_md(exports.stress_matrix_summary_md_path, matrix);
end

function write_longrun_summary_csv(path, run)
    fields = longrun_fields();
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%s\n', strjoin(fields, ','));
    values = cell(1, numel(fields));
    for k = 1:numel(fields)
        values{k} = csv_value(get_field(run, fields{k}, NaN));
    end
    fprintf(fid, '%s\n', strjoin(values, ','));
end

function write_longrun_summary_md(path, run)
    fields = longrun_fields();
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Long Run Summary\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    if string(get_field(run, 'reason', "")) == "runtime_cap_reached"
        fprintf(fid, 'Run incomplete: runtime_cap_reached.\n\n');
    end
    for k = 1:numel(fields)
        fprintf(fid, '- `%s`: %s\n', fields{k}, ...
            md_value(get_field(run, fields{k}, NaN)));
    end
end

function write_diagnostics_csv(path, run)
    diag = get_field(run, 'diagnostics', struct());
    steps = get_field(diag, 'steps', []);
    times = get_field(diag, 'times', []);
    n = numel(steps);
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fields = {'step', 'time', 'q_margin_min', 'div_after_projection', ...
        'newton_iterations', 'gmres_iterations', 'closure_iter', ...
        'closure_grad_norm', 'residual_reduction_ratio'};
    fprintf(fid, '%s\n', strjoin(fields, ','));
    for k = 1:n
        row = {pick(steps, k), pick(times, k), ...
            pick(get_field(diag, 'q_margin_min_series', []), k), ...
            pick(get_field(diag, 'div_after_projection_series', []), k), ...
            pick(get_field(diag, 'newton_iterations_series', []), k), ...
            pick(get_field(diag, 'gmres_iterations_series', []), k), ...
            pick(get_field(diag, 'closure_iter_series', []), k), ...
            pick(get_field(diag, 'closure_grad_norm_series', []), k), ...
            pick(get_field(diag, 'residual_reduction_ratio_series', []), k)};
        txt = cell(1, numel(row));
        for j = 1:numel(row)
            txt{j} = csv_value(row{j});
        end
        fprintf(fid, '%s\n', strjoin(txt, ','));
    end
end

function write_stress_matrix_csv(path, matrix)
    fields = stress_fields();
    cases = get_field(matrix, 'case_table', repmat(struct(), 0, 1));
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%s\n', strjoin(fields, ','));
    for k = 1:numel(cases)
        values = cell(1, numel(fields));
        for j = 1:numel(fields)
            values{j} = csv_value(get_field(cases(k), fields{j}, NaN));
        end
        fprintf(fid, '%s\n', strjoin(values, ','));
    end
end

function write_stress_matrix_md(path, matrix)
    fields = stress_fields();
    cases = get_field(matrix, 'case_table', repmat(struct(), 0, 1));
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Stress Matrix Summary\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, '| %s |\n', strjoin(fields, ' | '));
    fprintf(fid, '| %s |\n', strjoin(repmat({'---'}, 1, numel(fields)), ' | '));
    for k = 1:numel(cases)
        values = cell(1, numel(fields));
        for j = 1:numel(fields)
            values{j} = md_value(get_field(cases(k), fields{j}, NaN));
        end
        fprintf(fid, '| %s |\n', strjoin(values, ' | '));
    end
end

function fields = longrun_fields()
    fields = {'success', 'reason', 'conclusion', 'num_steps_completed', ...
        'runtime_total', 'max_div_after_projection', 'min_q_margin', ...
        'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_failure_count', 'newton_failure_count', ...
        'max_newton_iterations', 'max_gmres_iterations', ...
        'max_residual_reduction_ratio'};
end

function fields = stress_fields()
    fields = {'case_name', 'initial_condition', 'parameter_regime', ...
        'newton_tolerance', 'success', 'reason', 'conclusion', ...
        'num_steps_completed', 'max_div_after_projection', 'min_q_margin', ...
        'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_reset_count', 'closure_line_search_failure_count', ...
        'closure_failure_count', 'newton_failure_count', 'runtime_total'};
end

function value = pick(values, k)
    if numel(values) >= k
        value = values(k);
    else
        value = NaN;
    end
end

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_export_periodic_long_run_summary:OpenFailed', ...
            'could not open %s.', path);
    end
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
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

function out = md_value(value)
    if isnumeric(value) || islogical(value)
        if isscalar(value)
            out = sprintf('%.8g', double(value));
        else
            out = mat2str(value, 8);
        end
    elseif isstring(value) || ischar(value)
        out = char(value);
    else
        out = '';
    end
    out = strrep(out, '|', '\|');
end
