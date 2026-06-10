function status = BE2_periodic_status_from_saved_results(paths, opts)
%BE2_PERIODIC_STATUS_FROM_SAVED_RESULTS Build status from saved artifacts.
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
        path = char(files(k));
        [~, ~, ext] = fileparts(path);
        if strcmpi(ext, '.mat')
            rows = [rows; rows_from_mat(path)]; %#ok<AGROW>
        elseif strcmpi(ext, '.csv')
            rows = [rows; rows_from_csv(path)]; %#ok<AGROW>
        elseif strcmpi(ext, '.md')
            rows(end + 1, 1) = row_from_source_only(path); %#ok<AGROW>
        end
    end

    success_values = [rows.success];
    known_success = success_values(isfinite(success_values));
    status = struct();
    status.source_files = files(:);
    status.success_count = sum(known_success == 1);
    status.failure_count = sum(known_success == 0);
    status.max_div_after_projection = max_finite([rows.max_div_after_projection]);
    status.min_q_margin = min_finite([rows.min_q_margin]);
    status.closure_failure_count = sum_finite([rows.closure_failure_count]);
    status.newton_failure_count = sum_finite([rows.newton_failure_count]);
    status.production_candidate_periodic_solver = true;
    status.periodic_solver_status = "production_candidate_periodic_solver";
    status.production_validated = false;
    status.pressure_diagnostic_only = true;
    status.report_path = write_status_report(status, solver_opts);
end

function files = default_paths()
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    candidates = [ ...
        string(fullfile(root, 'reports', 'periodic_solver_runs', '*.mat')); ...
        string(fullfile(root, 'reports', 'bounded_smoke', '*.csv')); ...
        string(fullfile(root, 'reports', 'bounded_smoke', '*.md'))];
    files = string.empty(0, 1);
    for k = 1:numel(candidates)
        files = [files; expand_one(candidates(k))]; %#ok<AGROW>
    end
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
        keep = ~[listing.isdir];
        listing = listing(keep);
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

function row = empty_row()
    row = struct('source_file', "", 'success', NaN, ...
        'max_div_after_projection', NaN, 'min_q_margin', NaN, ...
        'closure_failure_count', NaN, 'newton_failure_count', NaN);
end

function rows = rows_from_mat(path)
    rows = repmat(empty_row(), 0, 1);
    data = load(path);
    if isfield(data, 'lightweight')
        r = row_from_source_only(path);
        if isfield(data.lightweight, 'summary') && ...
                isfield(data.lightweight.summary, 'run_info')
            r = fill_from_info(r, data.lightweight.summary.run_info);
        end
        rows(end + 1, 1) = r;
    end
    names = fieldnames(data);
    for k = 1:numel(names)
        value = data.(names{k});
        if isstruct(value)
            r = row_from_known_struct(path, value);
            if ~isempty(r)
                rows(end + 1, 1) = r; %#ok<AGROW>
            end
        end
    end
end

function r = row_from_known_struct(path, value)
    r = [];
    if isfield(value, 'success') && ...
            (isfield(value, 'max_div_after_projection') || ...
            isfield(value, 'min_q_margin'))
        r = row_from_source_only(path);
        r = fill_from_info(r, value);
    elseif isfield(value, 'cases')
        cases = value.cases;
        if isstruct(cases) && ~isempty(cases)
            r = row_from_source_only(path);
            r.success = double(all([cases.success]));
            r.max_div_after_projection = max_finite([cases.max_div_after_projection]);
            r.min_q_margin = min_finite([cases.min_q_margin]);
            r.closure_failure_count = sum_finite([cases.closure_failure_count]);
            r.newton_failure_count = sum_finite([cases.newton_failure_count]);
        end
    end
end

function rows = rows_from_csv(path)
    rows = repmat(empty_row(), 0, 1);
    try
        tbl = readtable(path, 'TextType', 'string');
    catch
        rows(end + 1, 1) = row_from_source_only(path);
        return;
    end
    if isempty(tbl)
        rows(end + 1, 1) = row_from_source_only(path);
        return;
    end
    names = string(tbl.Properties.VariableNames);
    r = row_from_source_only(path);
    if any(names == "success")
        values = double(tbl.success);
        values = values(isfinite(values));
        if ~isempty(values)
            r.success = double(all(values ~= 0));
        end
    end
    r.max_div_after_projection = table_max(tbl, names, ...
        "max_div_after_projection", "div_after_projection");
    r.min_q_margin = table_min(tbl, names, "min_q_margin", "q_margin_min");
    r.closure_failure_count = table_sum(tbl, names, "closure_failure_count");
    r.newton_failure_count = table_sum(tbl, names, "newton_failure_count");
    rows(end + 1, 1) = r;
end

function r = row_from_source_only(path)
    r = empty_row();
    r.source_file = string(path);
end

function r = fill_from_info(r, info)
    r.success = double(logical(get_field(info, 'success', false)));
    r.max_div_after_projection = get_field(info, 'max_div_after_projection', NaN);
    r.min_q_margin = get_field(info, 'min_q_margin', NaN);
    r.closure_failure_count = get_field(info, 'closure_failure_count', NaN);
    r.newton_failure_count = get_field(info, 'newton_failure_count', NaN);
end

function value = table_max(tbl, names, primary, fallback)
    if any(names == primary)
        x = double(tbl.(primary));
    elseif any(names == fallback)
        x = double(tbl.(fallback));
    else
        x = NaN;
    end
    value = max_finite(x);
end

function value = table_min(tbl, names, primary, fallback)
    if any(names == primary)
        x = double(tbl.(primary));
    elseif any(names == fallback)
        x = double(tbl.(fallback));
    else
        x = NaN;
    end
    value = min_finite(x);
end

function value = table_sum(tbl, names, name)
    if any(names == name)
        value = sum_finite(double(tbl.(name)));
    else
        value = NaN;
    end
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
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

function path = write_status_report(status, opts)
    if exist(opts.export_dir, 'dir') ~= 7
        mkdir(opts.export_dir);
    end
    path = fullfile(opts.export_dir, 'periodic_solver_status_from_saved_round40.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_periodic_status_from_saved_results:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver Status From Saved Results Round 40\n\n');
    fprintf(fid, '`periodic_solver_status`: production_candidate_periodic_solver\n\n');
    fprintf(fid, '`production_validated`: false\n\n');
    fprintf(fid, 'This is regenerated from saved artifacts only. ');
    fprintf(fid, 'It is not a fully production-validated solver.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, '- `source_file_count`: %d\n', numel(status.source_files));
    fprintf(fid, '- `success_count`: %d\n', status.success_count);
    fprintf(fid, '- `failure_count`: %d\n', status.failure_count);
    fprintf(fid, '- `max_div_after_projection`: %.16g\n', ...
        status.max_div_after_projection);
    fprintf(fid, '- `min_q_margin`: %.16g\n', status.min_q_margin);
    fprintf(fid, '- `closure_failure_count`: %.16g\n', ...
        status.closure_failure_count);
    fprintf(fid, '- `newton_failure_count`: %.16g\n\n', ...
        status.newton_failure_count);
    fprintf(fid, '## Source Files\n\n');
    for k = 1:numel(status.source_files)
        fprintf(fid, '- `%s`\n', char(status.source_files(k)));
    end
end
