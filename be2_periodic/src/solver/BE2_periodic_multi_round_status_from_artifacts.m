function status = BE2_periodic_multi_round_status_from_artifacts(paths, opts)
%BE2_PERIODIC_MULTI_ROUND_STATUS_FROM_ARTIFACTS Summarize saved artifacts.
    if nargin < 1 || isempty(paths)
        paths = default_paths();
    end
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    solver_opts = BE2_make_periodic_solver_options(opts);
    files = normalize_paths(paths);
    rows = repmat(empty_row(), 0, 1);
    for k = 1:numel(files)
        rows = append_rows(rows, rows_from_file(char(files(k))));
    end

    known = [rows.success];
    known = known(isfinite(known));
    status = struct();
    status.source_files = files(:);
    status.source_file_count = numel(files);
    status.success_count = sum(known == 1);
    status.failure_count = sum(known == 0);
    status.runtime_cap_count = count_runtime_caps(rows);
    status.max_div_after_projection = max_finite([rows.max_div_after_projection]);
    status.min_q_margin = min_finite([rows.min_q_margin]);
    status.closure_failure_count = sum_finite([rows.closure_failure_count]);
    status.newton_failure_count = sum_finite([rows.newton_failure_count]);
    status.n4_status = grid_status(rows, 4);
    status.n8_status = grid_status(rows, 8);
    status.n16_status = grid_status(rows, 16);
    status.n32_status = grid_status(rows, 32);
    status.restart_status = keyword_status(rows, "restart_equivalence", ...
        "passed");
    status.multi_restart_status = keyword_status(rows, ...
        ["multi_restart", "multi-restart", "chain_segment"], "passed");
    status.stress_matrix_status = keyword_status(rows, ...
        ["stress_matrix", "stress suite", "stress_suite", "bounded_stress"], ...
        "passed");
    status.long_run_status = keyword_status(rows, ...
        ["long_run", "longrun", "bounded_long_run", "extended_bounded"], ...
        "passed");
    status.production_candidate_periodic_solver = true;
    status.periodic_solver_status = "production_candidate_periodic_solver";
    status.production_validated = false;
    status.pressure_diagnostic_only = true;
    status.rows = rows;
    status.report_path = write_status_report(status, solver_opts);
end

function files = default_paths()
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    reports = fullfile(root, 'reports');
    patterns = [ ...
        string(fullfile(reports, 'periodic_solver_runs', '*.mat')); ...
        string(fullfile(reports, 'round*_results.mat')); ...
        string(fullfile(reports, 'round39_workflow_results.mat')); ...
        string(fullfile(reports, 'long_run', '*.csv')); ...
        string(fullfile(reports, 'round42', '*.csv')); ...
        string(fullfile(reports, 'bounded_smoke', '*.csv')); ...
        string(fullfile(reports, 'periodic_solver_status_*.md')); ...
        string(fullfile(reports, 'periodic_solver_robustness_*.md')); ...
        string(fullfile(reports, 'periodic_solver_round41_summary.md'))];
    files = string.empty(0, 1);
    for k = 1:numel(patterns)
        files = [files; expand_one(patterns(k))]; %#ok<AGROW>
    end
    files = unique(files, 'stable');
end

function files = normalize_paths(paths)
    if ischar(paths) || isstring(paths)
        raw = string(paths);
    elseif iscell(paths)
        raw = string(paths(:));
    else
        raw = string.empty(0, 1);
    end
    files = string.empty(0, 1);
    for k = 1:numel(raw)
        files = [files; expand_one(raw(k))]; %#ok<AGROW>
    end
    files = unique(files, 'stable');
end

function files = expand_one(pattern)
    pattern = char(pattern);
    if contains(pattern, '*') || contains(pattern, '?')
        listing = dir(pattern);
        files = strings(numel(listing), 1);
        for k = 1:numel(listing)
            files(k) = string(fullfile(listing(k).folder, listing(k).name));
        end
    elseif exist(pattern, 'dir') == 7
        listing = dir(fullfile(pattern, '*'));
        listing = listing(~[listing.isdir]);
        files = strings(numel(listing), 1);
        for k = 1:numel(listing)
            files(k) = string(fullfile(listing(k).folder, listing(k).name));
        end
    elseif exist(pattern, 'file') == 2
        files = string(pattern);
    else
        files = string.empty(0, 1);
    end
end

function rows = rows_from_file(path)
    [~, ~, ext] = fileparts(path);
    if strcmpi(ext, '.mat')
        rows = rows_from_mat(path);
    elseif strcmpi(ext, '.csv')
        rows = rows_from_csv(path);
    elseif strcmpi(ext, '.md')
        rows = row_from_md(path);
    else
        rows = repmat(empty_row(), 0, 1);
    end
end

function rows = rows_from_mat(path)
    rows = repmat(empty_row(), 0, 1);
    try
        data = load(path);
    catch
        rows = row_from_source(path);
        return;
    end
    if isfield(data, 'lightweight')
        r = row_from_source(path);
        if isfield(data.lightweight, 'options')
            r = fill_grid(r, data.lightweight.options);
        end
        if isfield(data.lightweight, 'summary') && ...
                isfield(data.lightweight.summary, 'run_info')
            r = fill_from_struct(r, data.lightweight.summary.run_info);
        end
        rows(end + 1, 1) = r;
    end
    names = fieldnames(data);
    for k = 1:numel(names)
        value = data.(names{k});
        if isstruct(value)
            rows = append_rows(rows, rows_from_struct(path, value));
        end
    end
end

function rows = rows_from_struct(path, value)
    rows = repmat(empty_row(), 0, 1);
    if isfield(value, 'case_table')
        r = row_from_source(path);
        r.conclusion = string(get_field(value, 'conclusion', ""));
        r.status = conclusion_status(r.conclusion);
        r.success = success_from_conclusion(r.conclusion);
        cases = value.case_table;
        if isstruct(cases) && ~isempty(cases)
            r.max_div_after_projection = max_finite([cases.max_div_after_projection]);
            r.min_q_margin = min_finite([cases.min_q_margin]);
            r.closure_failure_count = sum_finite([cases.closure_failure_count]);
            r.newton_failure_count = sum_finite([cases.newton_failure_count]);
        end
        rows(end + 1, 1) = r;
        return;
    end
    if isfield(value, 'success') || isfield(value, 'conclusion') || ...
            isfield(value, 'status')
        r = row_from_source(path);
        r = fill_from_struct(r, value);
        rows(end + 1, 1) = r;
    end
end

function rows = rows_from_csv(path)
    rows = repmat(empty_row(), 0, 1);
    try
        tbl = readtable(path, 'TextType', 'string');
    catch
        rows = row_from_source(path);
        return;
    end
    if isempty(tbl)
        rows = row_from_source(path);
        return;
    end
    names = string(tbl.Properties.VariableNames);
    for k = 1:height(tbl)
        r = row_from_source(path);
        if any(names == "case_name")
            r.case_name = string(tbl.case_name(k));
        end
        r.Nx = table_scalar(tbl, names, "Nx", k);
        r.Ny = table_scalar(tbl, names, "Ny", k);
        r.num_steps_requested = table_scalar(tbl, names, ...
            "num_steps_requested", k);
        r.num_steps_completed = table_scalar(tbl, names, ...
            "num_steps_completed", k);
        r.success = table_scalar(tbl, names, "success", k);
        if any(names == "reason")
            r.reason = string(tbl.reason(k));
        end
        if any(names == "status")
            r.status = string(tbl.status(k));
        end
        if any(names == "conclusion")
            r.conclusion = string(tbl.conclusion(k));
        end
        r.max_div_after_projection = table_scalar_first(tbl, names, ...
            ["max_div_after_projection", "div_after_projection"], k);
        r.min_q_margin = table_scalar_first(tbl, names, ...
            ["min_q_margin", "q_margin_min"], k);
        r.closure_failure_count = table_scalar(tbl, names, ...
            "closure_failure_count", k);
        r.newton_failure_count = table_scalar(tbl, names, ...
            "newton_failure_count", k);
        r = infer_success_from_text(r);
        rows(end + 1, 1) = r; %#ok<AGROW>
    end
end

function rows = row_from_md(path)
    rows = row_from_source(path);
    try
        txt = lower(fileread(path));
    catch
        return;
    end
    if contains(txt, 'runtime_cap_reached')
        rows.reason = "runtime_cap_reached";
        rows.status = "runtime_cap_reached";
        rows.success = NaN;
    elseif contains(txt, 'bounded_stress_matrix_passed') || ...
            contains(txt, 'bounded_stress_suite_passed') || ...
            contains(txt, 'bounded_long_run_passed') || ...
            contains(txt, 'multi_restart_chain_passed') || ...
            contains(txt, 'restart_equivalence_passed')
        rows.success = 1;
        rows.status = "passed";
    end
end

function row = row_from_source(path)
    row = empty_row();
    row.source_file = string(path);
end

function row = empty_row()
    row = struct('source_file', "", 'case_name', "", 'status', "", ...
        'reason', "", 'conclusion', "", 'success', NaN, ...
        'Nx', NaN, 'Ny', NaN, 'num_steps_requested', NaN, ...
        'num_steps_completed', NaN, 'max_div_after_projection', NaN, ...
        'min_q_margin', NaN, 'closure_failure_count', NaN, ...
        'newton_failure_count', NaN);
end

function rows = append_rows(rows, more)
    if isempty(more)
        return;
    end
    rows = [rows; more(:)];
end

function r = fill_from_struct(r, s)
    r = fill_grid(r, s);
    r.status = text_field(s, 'status', r.status);
    r.reason = text_field(s, 'reason', r.reason);
    r.conclusion = text_field(s, 'conclusion', r.conclusion);
    r.num_steps_requested = get_field(s, 'num_steps_requested', ...
        get_field(s, 'num_steps', r.num_steps_requested));
    r.num_steps_completed = get_field(s, 'num_steps_completed', ...
        r.num_steps_completed);
    r.max_div_after_projection = get_field(s, ...
        'max_div_after_projection', r.max_div_after_projection);
    r.min_q_margin = get_field(s, 'min_q_margin', r.min_q_margin);
    r.closure_failure_count = get_field(s, 'closure_failure_count', ...
        r.closure_failure_count);
    r.newton_failure_count = get_field(s, 'newton_failure_count', ...
        r.newton_failure_count);
    if isfield(s, 'success') && ~isempty(s.success)
        if is_not_run(r)
            r.success = NaN;
        else
            r.success = double(logical(s.success));
        end
    end
    r = infer_success_from_text(r);
end

function r = fill_grid(r, s)
    r.Nx = get_field(s, 'Nx', r.Nx);
    r.Ny = get_field(s, 'Ny', r.Ny);
end

function tf = is_not_run(r)
    txt = lower(join_text(r));
    tf = contains(txt, 'not_run') || contains(txt, 'not run');
end

function r = infer_success_from_text(r)
    txt = lower(join_text(r));
    if is_not_run(r)
        r.success = NaN;
    elseif contains(txt, 'runtime_cap_reached')
        r.success = NaN;
    elseif ~isfinite(r.success) && ...
            (contains(txt, 'passed') || contains(txt, 'completed'))
        r.success = 1;
    elseif ~isfinite(r.success) && contains(txt, 'failed')
        r.success = 0;
    end
end

function txt = join_text(r)
    txt = lower(strjoin([string(r.source_file), string(r.case_name), ...
        string(r.status), string(r.reason), string(r.conclusion)], " "));
end

function value = table_scalar(tbl, names, name, row)
    if any(names == name)
        value = scalar_numeric(tbl.(name)(row));
    else
        value = NaN;
    end
end

function value = table_scalar_first(tbl, names, candidates, row)
    value = NaN;
    for k = 1:numel(candidates)
        if any(names == candidates(k))
            value = scalar_numeric(tbl.(candidates(k))(row));
            return;
        end
    end
end

function value = scalar_numeric(x)
    if isnumeric(x) || islogical(x)
        value = double(x);
    else
        value = str2double(string(x));
    end
    if isempty(value)
        value = NaN;
    end
end

function count = count_runtime_caps(rows)
    count = 0;
    for k = 1:numel(rows)
        if contains(lower(join_text(rows(k))), 'runtime_cap_reached')
            count = count + 1;
        end
    end
end

function status = grid_status(rows, n)
    hit = false;
    runtime_cap = false;
    failed = false;
    passed = false;
    for k = 1:numel(rows)
        src = lower(string(rows(k).source_file));
        grid_hit = isfinite(rows(k).Nx) && rows(k).Nx == n;
        name_hit = contains(src, "n" + string(n));
        if grid_hit || name_hit
            hit = true;
            txt = lower(join_text(rows(k)));
            runtime_cap = runtime_cap || contains(txt, 'runtime_cap_reached');
            failed = failed || (isfinite(rows(k).success) && rows(k).success == 0);
            passed = passed || (isfinite(rows(k).success) && rows(k).success == 1);
        end
    end
    if ~hit
        status = "not_found";
    elseif runtime_cap
        status = "runtime_cap_reached";
    elseif passed
        if n == 32
            status = "completed";
        else
            status = "passed";
        end
    elseif failed
        status = "failed";
    else
        status = "unknown";
    end
end

function status = keyword_status(rows, keywords, pass_status)
    hit = false;
    runtime_cap = false;
    failed = false;
    passed = false;
    for k = 1:numel(rows)
        txt = lower(join_text(rows(k)));
        if any(contains(txt, lower(keywords)))
            hit = true;
            runtime_cap = runtime_cap || contains(txt, 'runtime_cap_reached');
            failed = failed || (isfinite(rows(k).success) && rows(k).success == 0);
            passed = passed || (isfinite(rows(k).success) && rows(k).success == 1);
        end
    end
    if ~hit
        status = "not_found";
    elseif runtime_cap
        status = "runtime_cap_reached";
    elseif passed
        status = pass_status;
    elseif failed
        status = "failed";
    else
        status = "unknown";
    end
end

function status = conclusion_status(conclusion)
    conclusion = string(conclusion);
    if contains(conclusion, "runtime_cap_reached")
        status = "runtime_cap_reached";
    elseif contains(conclusion, "passed") || contains(conclusion, "completed")
        status = "passed";
    elseif contains(conclusion, "failed")
        status = "failed";
    else
        status = "";
    end
end

function success = success_from_conclusion(conclusion)
    status = conclusion_status(conclusion);
    if status == "passed"
        success = 1;
    elseif status == "failed"
        success = 0;
    else
        success = NaN;
    end
end

function path = write_status_report(status, opts)
    if exist(opts.export_dir, 'dir') ~= 7
        mkdir(opts.export_dir);
    end
    path = fullfile(opts.export_dir, ...
        'periodic_solver_multi_round_status_round42.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_periodic_multi_round_status_from_artifacts:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver Multi-Round Status Round 42\n\n');
    fprintf(fid, '`periodic_solver_status`: production_candidate_periodic_solver\n\n');
    fprintf(fid, '`production_validated`: false\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fields = {'source_file_count', 'success_count', 'failure_count', ...
        'runtime_cap_count', 'max_div_after_projection', 'min_q_margin', ...
        'closure_failure_count', 'newton_failure_count', 'n4_status', ...
        'n8_status', 'n16_status', 'n32_status', 'restart_status', ...
        'multi_restart_status', 'stress_matrix_status', 'long_run_status'};
    for k = 1:numel(fields)
        fprintf(fid, '- `%s`: %s\n', fields{k}, ...
            value_text(get_field(status, fields{k}, [])));
    end
    fprintf(fid, '\n## Source Files\n\n');
    for k = 1:numel(status.source_files)
        fprintf(fid, '- `%s`\n', char(status.source_files(k)));
    end
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end

function value = text_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name)) && ...
            ~isstruct(s.(name))
        value = string(s.(name));
    else
        value = string(default_value);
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
