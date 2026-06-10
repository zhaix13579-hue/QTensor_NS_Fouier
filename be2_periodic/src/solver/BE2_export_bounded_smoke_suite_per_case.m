function exports = BE2_export_bounded_smoke_suite_per_case(suite, opts)
%BE2_EXPORT_BOUNDED_SMOKE_SUITE_PER_CASE Export bounded suite case histories.
    if nargin < 1 || isempty(suite) || ~isfield(suite, 'cases')
        suite = BE2_run_periodic_bounded_smoke_suite(struct());
    end
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    base_opts = BE2_make_periodic_solver_options(opts);
    export_dir = fullfile(base_opts.export_dir, 'bounded_smoke');
    if exist(export_dir, 'dir') ~= 7
        mkdir(export_dir);
    end

    cases = suite.cases;
    case_exports = repmat(empty_case_export(), numel(cases), 1);
    summary_rows = repmat(empty_summary_row(), numel(cases), 1);
    fields = history_fields();

    for k = 1:numel(cases)
        c = cases(k);
        prefix = case_prefix(c.name, k);
        case_opts = base_opts;
        case_opts.Nx = c.Nx;
        case_opts.Ny = c.Ny;
        case_opts.num_steps = c.num_steps;
        case_opts.T = [];
        case_opts.initial_case = c.initial_case;
        case_opts.save_lightweight = false;

        [result, run_info] = BE2_run_periodic_case(case_opts);
        check = BE2_check_periodic_solver_diagnostic_thresholds( ...
            result, run_info, case_opts);

        history_csv = fullfile(export_dir, [prefix '_history.csv']);
        run_info_md = fullfile(export_dir, [prefix '_run_info.md']);
        write_history_csv(history_csv, result.history, fields);
        write_case_run_info_md(run_info_md, c, run_info, check);

        case_exports(k).case_name = string(c.name);
        case_exports(k).history_csv_path = history_csv;
        case_exports(k).run_info_md_path = run_info_md;
        case_exports(k).success = run_info.success;
        case_exports(k).threshold_pass = check.pass;

        summary_rows(k) = make_summary_row(c, run_info, check);
    end

    summary_csv = fullfile(export_dir, 'bounded_smoke_summary.csv');
    summary_md = fullfile(export_dir, 'bounded_smoke_summary.md');
    write_summary_csv(summary_csv, summary_rows);
    write_summary_md(summary_md, summary_rows);

    exports = struct();
    exports.export_dir = export_dir;
    exports.case_exports = case_exports;
    exports.summary_csv_path = summary_csv;
    exports.summary_md_path = summary_md;
    exports.pressure_diagnostic_only = true;
    exports.saved_heavy_blocks = false;
end

function s = empty_case_export()
    s = struct('case_name', "", 'history_csv_path', "", ...
        'run_info_md_path', "", 'success', false, 'threshold_pass', false);
end

function s = empty_summary_row()
    s = struct('case_name', "", 'Nx', NaN, 'Ny', NaN, 'num_steps', NaN, ...
        'initial_case', "", 'success', false, 'reason', "", ...
        'max_div_after_projection', NaN, 'min_q_margin', NaN, ...
        'max_closure_iter', NaN, 'max_closure_grad_norm', NaN, ...
        'closure_failure_count', NaN, 'newton_failure_count', NaN, ...
        'runtime_total', NaN, 'threshold_pass', false);
end

function row = make_summary_row(c, run_info, check)
    row = empty_summary_row();
    row.case_name = string(c.name);
    row.Nx = c.Nx;
    row.Ny = c.Ny;
    row.num_steps = c.num_steps;
    row.initial_case = string(c.initial_case);
    row.success = logical(get_field(run_info, 'success', false));
    row.reason = string(get_field(run_info, 'reason', 'unknown'));
    row.max_div_after_projection = get_field(run_info, ...
        'max_div_after_projection', NaN);
    row.min_q_margin = get_field(run_info, 'min_q_margin', NaN);
    row.max_closure_iter = get_field(run_info, 'max_closure_iter', NaN);
    row.max_closure_grad_norm = get_field(run_info, ...
        'max_closure_grad_norm', NaN);
    row.closure_failure_count = get_field(run_info, ...
        'closure_failure_count', NaN);
    row.newton_failure_count = get_field(run_info, ...
        'newton_failure_count', NaN);
    row.runtime_total = get_field(run_info, 'runtime_total', NaN);
    row.threshold_pass = logical(get_field(check, 'pass', false));
end

function fields = history_fields()
    fields = {'step', 'time', 'newton_iterations', 'gmres_iterations', ...
        'initial_residual_norm', 'final_residual_norm', ...
        'residual_reduction_ratio', 'q_margin_min', ...
        'qbar_projection_count', 'div_after_projection', 'pressure_mean', ...
        'closure_max_iter', 'closure_max_grad_norm', 'closure_reset_count', ...
        'closure_failure_count', 'closure_line_search_failure_count', ...
        'runtime'};
end

function prefix = case_prefix(name, k)
    token = regexp(char(name), '^(case_[A-Za-z0-9]+)', 'match', 'once');
    if isempty(token)
        token = sprintf('case_%d', k);
    end
    prefix = regexprep(token, '[^A-Za-z0-9_]', '_');
end

function write_history_csv(path, history, fields)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_export_bounded_smoke_suite_per_case:OpenFailed', ...
            'could not open %s for writing.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%s\n', strjoin(fields, ','));
    for k = 1:numel(history)
        values = cell(1, numel(fields));
        for j = 1:numel(fields)
            values{j} = csv_value(get_field(history(k), fields{j}, NaN));
        end
        fprintf(fid, '%s\n', strjoin(values, ','));
    end
end

function write_case_run_info_md(path, c, run_info, check)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_export_bounded_smoke_suite_per_case:OpenFailed', ...
            'could not open %s for writing.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Bounded Smoke Case Run Info\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, '- `case_name`: %s\n', char(c.name));
    fprintf(fid, '- `Nx`: %.16g\n', c.Nx);
    fprintf(fid, '- `Ny`: %.16g\n', c.Ny);
    fprintf(fid, '- `num_steps`: %.16g\n', c.num_steps);
    fprintf(fid, '- `initial_case`: %s\n', char(c.initial_case));
    names = fieldnames(run_info);
    for k = 1:numel(names)
        fprintf(fid, '- `%s`: %s\n', names{k}, md_value(run_info.(names{k})));
    end
    fprintf(fid, '- `threshold_pass`: %d\n', logical(check.pass));
    if ~isempty(check.fail_reasons)
        fprintf(fid, '- `fail_reasons`: %s\n', ...
            char(strjoin(string(check.fail_reasons), ', ')));
    end
end

function write_summary_csv(path, rows)
    fields = summary_fields();
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_export_bounded_smoke_suite_per_case:OpenFailed', ...
            'could not open %s for writing.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%s\n', strjoin(fields, ','));
    for k = 1:numel(rows)
        values = cell(1, numel(fields));
        for j = 1:numel(fields)
            values{j} = csv_value(rows(k).(fields{j}));
        end
        fprintf(fid, '%s\n', strjoin(values, ','));
    end
end

function write_summary_md(path, rows)
    fields = summary_fields();
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_export_bounded_smoke_suite_per_case:OpenFailed', ...
            'could not open %s for writing.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Bounded Smoke Per-Case Summary\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, '| %s |\n', strjoin(fields, ' | '));
    fprintf(fid, '| %s |\n', strjoin(repmat({'---'}, 1, numel(fields)), ' | '));
    for k = 1:numel(rows)
        values = cell(1, numel(fields));
        for j = 1:numel(fields)
            values{j} = md_value(rows(k).(fields{j}));
        end
        fprintf(fid, '| %s |\n', strjoin(values, ' | '));
    end
end

function fields = summary_fields()
    fields = {'case_name', 'Nx', 'Ny', 'num_steps', 'initial_case', ...
        'success', 'reason', 'max_div_after_projection', 'min_q_margin', ...
        'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_failure_count', 'newton_failure_count', 'runtime_total', ...
        'threshold_pass'};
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
