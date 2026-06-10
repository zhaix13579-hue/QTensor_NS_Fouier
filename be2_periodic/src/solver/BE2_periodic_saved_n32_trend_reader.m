function trend32 = BE2_periodic_saved_n32_trend_reader(paths, opts)
%BE2_PERIODIC_SAVED_N32_TREND_READER Summarize saved n32 artifacts.
%   This reader inspects MAT/CSV artifacts only; it does not rerun solvers.
    if nargin < 1
        paths = [];
    end
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    files_or_rows = normalize_inputs(paths, opts);
    rows = repmat(empty_row(), 0, 1);
    if isstruct(files_or_rows) && isfield(files_or_rows, 'rows')
        rows = files_or_rows.rows(:);
        source_count = numel(rows);
    else
        files = string(files_or_rows(:));
        source_count = numel(files);
        for k = 1:numel(files)
            rows = [rows; rows_from_file(files(k))]; %#ok<AGROW>
        end
    end
    rows = keep_n32_rows(rows);
    trend32 = summarize_rows(rows, source_count, opts);
    trend32.summary_paths = write_trend_exports(trend32, opts);
end

function input = normalize_inputs(paths, opts)
    if isempty(paths)
        input = default_paths(opts);
    elseif isstruct(paths)
        if isfield(paths, 'case_name') || isfield(paths, 'Nx')
            input = struct('rows', rows_from_struct_array(paths(:), ""));
        else
            input = paths;
        end
    elseif iscell(paths)
        input = string(paths);
    else
        input = string(paths);
    end
end

function files = default_paths(opts)
    solver_opts = BE2_make_periodic_solver_options(opts);
    root = fileparts(solver_opts.export_dir);
    patterns = [ ...
        string(fullfile(root, 'reports', 'periodic_solver_runs', ...
        '*n32*.mat')); ...
        string(fullfile(root, 'reports', 'round42', '*n32*.csv')); ...
        string(fullfile(root, 'reports', 'round43', '*n32*.csv')); ...
        string(fullfile(root, 'reports', 'round44', '*n32*.csv'))];
    files = strings(0, 1);
    for k = 1:numel(patterns)
        d = dir(patterns(k));
        for j = 1:numel(d)
            p = string(fullfile(d(j).folder, d(j).name));
            if contains(p, "n32_saved_trend_summary")
                continue;
            end
            files(end + 1, 1) = p; %#ok<AGROW>
        end
    end
    files = unique(files, 'stable');
end

function rows = rows_from_file(path)
    rows = repmat(empty_row(), 0, 1);
    if strlength(path) == 0 || exist(path, 'file') ~= 2
        return;
    end
    [~, ~, ext] = fileparts(char(path));
    try
        if strcmpi(ext, '.mat')
            rows = rows_from_mat(path);
        elseif strcmpi(ext, '.csv')
            rows = rows_from_csv(path);
        end
    catch
        rows = repmat(empty_row(), 0, 1);
    end
end

function rows = rows_from_mat(path)
    data = load(char(path));
    rows = repmat(empty_row(), 0, 1);
    if isfield(data, 'lightweight')
        rows = row_from_lightweight(data.lightweight, path);
    else
        names = fieldnames(data);
        for k = 1:numel(names)
            item = data.(names{k});
            if isstruct(item)
                rows = [rows; rows_from_struct(item, path)]; %#ok<AGROW>
            end
        end
    end
end

function rows = rows_from_csv(path)
    tbl = readtable(char(path), 'TextType', 'string');
    rows = repmat(empty_row(), height(tbl), 1);
    names = string(tbl.Properties.VariableNames);
    for k = 1:height(tbl)
        rows(k) = empty_row();
        rows(k).source_path = string(path);
        rows(k).case_name = table_value(tbl, names, "case_name", k, ...
            "csv_row_" + string(k));
        rows(k).Nx = table_value(tbl, names, "Nx", k, NaN);
        rows(k).Ny = table_value(tbl, names, "Ny", k, NaN);
        rows(k).total_steps = first_finite([ ...
            table_value(tbl, names, "total_steps_completed", k, NaN), ...
            table_value(tbl, names, "num_steps_completed", k, NaN)]);
        rows(k).runtime_per_step = table_value(tbl, names, ...
            "runtime_per_step", k, NaN);
        rows(k).max_div_after_projection = table_value(tbl, names, ...
            "max_div_after_projection", k, NaN);
        rows(k).min_q_margin = table_value(tbl, names, "min_q_margin", ...
            k, NaN);
        rows(k).max_closure_iter = table_value(tbl, names, ...
            "max_closure_iter", k, NaN);
        rows(k).max_gmres_iterations = table_value(tbl, names, ...
            "max_gmres_iterations", k, NaN);
        rows(k).closure_failure_count = table_value(tbl, names, ...
            "closure_failure_count", k, NaN);
        rows(k).newton_failure_count = table_value(tbl, names, ...
            "newton_failure_count", k, NaN);
        rows(k).success = logical(table_value(tbl, names, "success", k, 0));
        rows(k).reason = table_value(tbl, names, "reason", k, "");
        rows(k).conclusion = table_value(tbl, names, "conclusion", k, "");
    end
end

function row = row_from_lightweight(lw, path)
    row = empty_row();
    row.source_path = string(path);
    row.case_name = string(strip_extension(path));
    row.Nx = get_nested(lw, {'options', 'Nx'}, NaN);
    row.Ny = get_nested(lw, {'options', 'Ny'}, NaN);
    info = get_nested(lw, {'summary', 'run_info'}, struct());
    history = get_field(lw, 'history', []);
    row.total_steps = get_field(info, 'num_steps_completed', ...
        max_history_field(history, 'step'));
    row.runtime_per_step = runtime_per_step(get_field(info, ...
        'runtime_total', NaN), row.total_steps);
    row.max_div_after_projection = get_field(info, ...
        'max_div_after_projection', NaN);
    row.min_q_margin = get_field(info, 'min_q_margin', NaN);
    row.max_closure_iter = get_field(info, 'max_closure_iter', NaN);
    row.max_gmres_iterations = max_history_field(history, ...
        'gmres_iterations');
    row.closure_failure_count = get_field(info, ...
        'closure_failure_count', NaN);
    row.newton_failure_count = get_field(info, 'newton_failure_count', NaN);
    row.success = logical(get_field(info, 'success', false));
    row.reason = string(get_field(info, 'reason', ""));
    row.conclusion = row.reason;
end

function rows = rows_from_struct(s, path)
    rows = repmat(empty_row(), 0, 1);
    if isfield(s, 'Nx') || isfield(s, 'Ny') || isfield(s, 'case_name')
        row = empty_row();
        row.source_path = string(path);
        row.case_name = string(get_field(s, 'case_name', strip_extension(path)));
        row.Nx = get_field(s, 'Nx', NaN);
        row.Ny = get_field(s, 'Ny', NaN);
        row.total_steps = first_finite([ ...
            get_field(s, 'total_steps_completed', NaN), ...
            get_field(s, 'num_steps_completed', NaN)]);
        row.runtime_per_step = get_field(s, 'runtime_per_step', NaN);
        row.max_div_after_projection = get_field(s, ...
            'max_div_after_projection', NaN);
        row.min_q_margin = get_field(s, 'min_q_margin', NaN);
        row.max_closure_iter = get_field(s, 'max_closure_iter', NaN);
        row.max_gmres_iterations = get_field(s, ...
            'max_gmres_iterations', NaN);
        row.closure_failure_count = get_field(s, ...
            'closure_failure_count', NaN);
        row.newton_failure_count = get_field(s, ...
            'newton_failure_count', NaN);
        row.success = logical(get_field(s, 'success', false));
        row.reason = string(get_field(s, 'reason', ""));
        row.conclusion = string(get_field(s, 'conclusion', ""));
        rows = row;
    end
    if isfield(s, 'case_table')
        rows = [rows; rows_from_struct_array(s.case_table, path)];
    end
end

function rows = rows_from_struct_array(items, path)
    rows = repmat(empty_row(), 0, 1);
    for k = 1:numel(items)
        rows = [rows; rows_from_struct(items(k), path)]; %#ok<AGROW>
    end
end

function rows = keep_n32_rows(rows)
    keep = false(numel(rows), 1);
    for k = 1:numel(rows)
        keep(k) = (rows(k).Nx == 32 && rows(k).Ny == 32) || ...
            contains(lower(rows(k).case_name), "n32") || ...
            contains(lower(rows(k).source_path), "n32");
    end
    rows = rows(keep);
end

function trend = summarize_rows(rows, source_count, opts)
    trend = struct();
    trend.source_file_count = source_count;
    trend.run_count = numel(rows);
    trend.rows = rows;
    trend.total_steps_by_run = [rows.total_steps];
    trend.runtime_per_step_by_run = [rows.runtime_per_step];
    trend.max_div_after_projection_by_run = [rows.max_div_after_projection];
    trend.min_q_margin_by_run = [rows.min_q_margin];
    trend.max_closure_iter_by_run = [rows.max_closure_iter];
    trend.max_gmres_iterations_by_run = [rows.max_gmres_iterations];
    trend.closure_failure_count_total = sum_finite( ...
        [rows.closure_failure_count]);
    trend.newton_failure_count_total = sum_finite([rows.newton_failure_count]);
    trend.conclusion = choose_conclusion(trend, opts);
    trend.pressure_diagnostic_only = true;
    trend.production_validated = false;
end

function conclusion = choose_conclusion(trend, opts)
    if trend.run_count == 0
        conclusion = "n32_saved_trends_incomplete";
        return;
    end
    min_q = min_finite(trend.min_q_margin_by_run);
    max_div = max_finite(trend.max_div_after_projection_by_run);
    threshold_q = get_field(opts, 'threshold_min_q_margin', 1.0e-6);
    threshold_div = get_field(opts, 'threshold_max_div_after_projection', ...
        1.0e-6);
    if trend.closure_failure_count_total > 0 || ...
            trend.newton_failure_count_total > 0 || ...
            min_q < threshold_q || max_div > threshold_div
        conclusion = "n32_saved_trends_show_diagnostic_degradation";
        return;
    end
    r = trend.runtime_per_step_by_run;
    r = r(isfinite(r) & r > 0);
    if numel(r) >= 2 && max(r) / max(min(r), eps) > 1.5
        conclusion = "n32_saved_trends_show_runtime_growth";
    else
        conclusion = "n32_saved_trends_stable";
    end
end

function paths = write_trend_exports(trend, opts)
    solver_opts = BE2_make_periodic_solver_options(opts);
    out_dir = fullfile(solver_opts.export_dir, 'round44');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    paths = struct();
    paths.csv = fullfile(out_dir, 'n32_saved_trend_summary.csv');
    paths.md = fullfile(out_dir, 'n32_saved_trend_summary.md');
    write_rows_csv(paths.csv, trend.rows);
    fid = fopen(paths.md, 'w');
    if fid < 0
        error('BE2_periodic_saved_n32_trend_reader:OpenFailed', ...
            'could not open %s.', paths.md);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 44 Saved N32 Trend Summary\n\n');
    fprintf(fid, 'This reader uses saved artifacts only; no solver rerun.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, '- `source_file_count`: %.16g\n', ...
        double(trend.source_file_count));
    fprintf(fid, '- `run_count`: %.16g\n', double(trend.run_count));
    fprintf(fid, '- `conclusion`: %s\n\n', char(trend.conclusion));
    write_rows_md(fid, trend.rows);
end

function write_rows_csv(path, rows)
    fields = row_fields();
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_periodic_saved_n32_trend_reader:OpenFailed', ...
            'could not open %s.', path);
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

function write_rows_md(fid, rows)
    fields = row_fields();
    fprintf(fid, '| %s |\n', strjoin(fields, ' | '));
    fprintf(fid, '| %s |\n', strjoin(repmat({'---'}, 1, ...
        numel(fields)), ' | '));
    for k = 1:numel(rows)
        values = cell(1, numel(fields));
        for j = 1:numel(fields)
            values{j} = md_value(rows(k).(fields{j}));
        end
        fprintf(fid, '| %s |\n', strjoin(values, ' | '));
    end
end

function fields = row_fields()
    fields = {'case_name', 'source_path', 'Nx', 'Ny', 'total_steps', ...
        'runtime_per_step', 'max_div_after_projection', 'min_q_margin', ...
        'max_closure_iter', 'max_gmres_iterations', ...
        'closure_failure_count', 'newton_failure_count', 'success', ...
        'reason', 'conclusion'};
end

function row = empty_row()
    row = struct('case_name', "", 'source_path', "", 'Nx', NaN, ...
        'Ny', NaN, 'total_steps', NaN, 'runtime_per_step', NaN, ...
        'max_div_after_projection', NaN, 'min_q_margin', NaN, ...
        'max_closure_iter', NaN, 'max_gmres_iterations', NaN, ...
        'closure_failure_count', NaN, 'newton_failure_count', NaN, ...
        'success', false, 'reason', "", 'conclusion', "");
end

function value = table_value(tbl, names, name, k, default_value)
    idx = find(names == name, 1);
    if isempty(idx)
        value = default_value;
        return;
    end
    value = tbl{k, idx};
    if iscell(value)
        value = value{1};
    end
    if (isstring(default_value) || ischar(default_value)) && ...
            ~(isstring(value) || ischar(value))
        value = string(value);
    elseif isnumeric(default_value) && ~(isnumeric(value) || islogical(value))
        value = str2double(string(value));
    end
end

function value = get_nested(s, names, default_value)
    value = s;
    for k = 1:numel(names)
        if isstruct(value) && isfield(value, names{k})
            value = value.(names{k});
        else
            value = default_value;
            return;
        end
    end
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end

function value = first_finite(values)
    values = values(isfinite(values));
    if isempty(values)
        value = NaN;
    else
        value = values(1);
    end
end

function value = max_history_field(history, name)
    if isempty(history) || ~isstruct(history) || ~isfield(history, name)
        value = NaN;
        return;
    end
    values = [history.(name)];
    value = max_finite(values);
end

function value = runtime_per_step(total, steps)
    if isfinite(total) && isfinite(steps) && steps > 0
        value = total ./ steps;
    else
        value = NaN;
    end
end

function value = max_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = NaN; else, value = max(x); end
end

function value = min_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = NaN; else, value = min(x); end
end

function value = sum_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = 0; else, value = sum(x); end
end

function name = strip_extension(path)
    [~, name] = fileparts(char(path));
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

function out = md_value(value)
    if isnumeric(value) || islogical(value)
        if isscalar(value)
            out = sprintf('%.8g', double(value));
        else
            out = mat2str(double(value(:))', 8);
        end
    elseif isstring(value) || ischar(value)
        out = join_text(value, '; ');
    else
        out = '';
    end
    out = strrep(out, '|', '\|');
end

function text = join_text(value, delimiter)
    text = strjoin(cellstr(string(value(:))), delimiter);
end
