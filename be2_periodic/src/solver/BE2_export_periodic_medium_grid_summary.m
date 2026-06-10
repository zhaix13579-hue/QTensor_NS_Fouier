function exports = BE2_export_periodic_medium_grid_summary(case16long, case32ext, trend, opts)
%BE2_EXPORT_PERIODIC_MEDIUM_GRID_SUMMARY Export Round 43 summaries.
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    solver_opts = BE2_make_periodic_solver_options(opts);
    out_dir = fullfile(solver_opts.export_dir, 'round43');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end

    exports = struct();
    exports.export_dir = out_dir;
    exports.n16_bounded_long_summary_csv_path = fullfile(out_dir, ...
        'n16_bounded_long_summary.csv');
    exports.n16_bounded_long_summary_md_path = fullfile(out_dir, ...
        'n16_bounded_long_summary.md');
    exports.n32_capped_extended_summary_csv_path = fullfile(out_dir, ...
        'n32_capped_extended_summary.csv');
    exports.n32_capped_extended_summary_md_path = fullfile(out_dir, ...
        'n32_capped_extended_summary.md');
    exports.cross_grid_diagnostics_summary_csv_path = fullfile(out_dir, ...
        'cross_grid_diagnostics_summary.csv');
    exports.cross_grid_diagnostics_summary_md_path = fullfile(out_dir, ...
        'cross_grid_diagnostics_summary.md');
    exports.combined_round43_summary_csv_path = fullfile(out_dir, ...
        'combined_round43_summary.csv');
    exports.combined_round43_summary_md_path = fullfile(out_dir, ...
        'combined_round43_summary.md');
    exports.pressure_diagnostic_only = true;
    exports.saved_heavy_blocks = false;

    row16 = summary_row(case16long, "round43_n16_bounded_long");
    row32 = summary_row(case32ext, "round43_n32_capped_extended");
    trend_rows = trend_rows_from_summary(trend);
    write_csv(exports.n16_bounded_long_summary_csv_path, row16);
    write_md(exports.n16_bounded_long_summary_md_path, row16, ...
        'Round 43 N16 Bounded Long Summary');
    write_csv(exports.n32_capped_extended_summary_csv_path, row32);
    write_md(exports.n32_capped_extended_summary_md_path, row32, ...
        'Round 43 N32 Capped Extended Summary');
    write_csv(exports.cross_grid_diagnostics_summary_csv_path, trend_rows);
    write_md(exports.cross_grid_diagnostics_summary_md_path, trend_rows, ...
        'Round 43 Cross-Grid Diagnostics Summary');
    write_csv(exports.combined_round43_summary_csv_path, [row16; row32; trend_rows]);
    write_md(exports.combined_round43_summary_md_path, [row16; row32; trend_rows], ...
        'Round 43 Combined Medium-Grid Summary');
end

function rows = trend_rows_from_summary(trend)
    rows = repmat(empty_row(), 0, 1);
    if isstruct(trend) && isfield(trend, 'case_table')
        cases = trend.case_table;
        rows = repmat(empty_row(), numel(cases), 1);
        for k = 1:numel(cases)
            rows(k) = summary_row(cases(k), ...
                "round43_cross_grid_case_" + string(k));
            if strlength(rows(k).conclusion) == 0
                rows(k).conclusion = string(get_field(trend, ...
                    'conclusion', ""));
            end
        end
    end
end

function row = summary_row(s, default_case_name)
    row = empty_row();
    row.case_name = string(get_field(s, 'case_name', default_case_name));
    row.Nx = get_field(s, 'Nx', NaN);
    row.Ny = get_field(s, 'Ny', NaN);
    row.num_steps_requested = get_field(s, 'num_steps_requested', NaN);
    row.num_steps_completed = get_field(s, 'num_steps_completed', NaN);
    row.success = double(logical(get_field(s, 'success', false)));
    row.reason = string(get_field(s, 'reason', ""));
    row.conclusion = string(get_field(s, 'conclusion', ""));
    row.runtime_total = get_field(s, 'runtime_total', NaN);
    row.runtime_per_step = get_field(s, 'runtime_per_step', ...
        runtime_per_step(row.runtime_total, row.num_steps_completed));
    row.max_div_after_projection = get_field(s, ...
        'max_div_after_projection', NaN);
    row.min_q_margin = get_field(s, 'min_q_margin', NaN);
    row.max_closure_iter = get_field(s, 'max_closure_iter', NaN);
    row.max_closure_grad_norm = get_field(s, 'max_closure_grad_norm', NaN);
    row.closure_failure_count = get_field(s, 'closure_failure_count', NaN);
    row.newton_failure_count = get_field(s, 'newton_failure_count', NaN);
    row.max_newton_iterations = get_field(s, 'max_newton_iterations', NaN);
    row.max_gmres_iterations = get_field(s, 'max_gmres_iterations', NaN);
    if isfield(s, 'threshold_pass')
        row.threshold_pass = double(logical(s.threshold_pass));
    else
        check = get_field(s, 'threshold_check', struct());
        row.threshold_pass = double(isstruct(check) && ...
            isfield(check, 'pass') && logical(check.pass));
    end
end

function row = empty_row()
    row = struct('case_name', "", 'Nx', NaN, 'Ny', NaN, ...
        'num_steps_requested', NaN, 'num_steps_completed', NaN, ...
        'success', NaN, 'reason', "", 'conclusion', "", ...
        'runtime_total', NaN, 'runtime_per_step', NaN, ...
        'max_div_after_projection', NaN, 'min_q_margin', NaN, ...
        'max_closure_iter', NaN, 'max_closure_grad_norm', NaN, ...
        'closure_failure_count', NaN, 'newton_failure_count', NaN, ...
        'max_newton_iterations', NaN, 'max_gmres_iterations', NaN, ...
        'threshold_pass', NaN);
end

function write_csv(path, rows)
    fields = summary_fields();
    fid = open_file(path);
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

function write_md(path, rows, title)
    fields = summary_fields();
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# %s\n\n', title);
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, 'No heavy closure blocks, dense JVP matrices, or Krylov ');
    fprintf(fid, 'vectors are exported.\n\n');
    fprintf(fid, '| %s |\n', strjoin(fields, ' | '));
    fprintf(fid, '| %s |\n', strjoin(repmat({'---'}, 1, numel(fields)), ' | '));
    for k = 1:numel(rows)
        values = cell(1, numel(fields));
        for j = 1:numel(fields)
            values{j} = md_value(rows(k).(fields{j}));
        end
        fprintf(fid, '| %s |\n', strjoin(values, ' | '));
        if rows(k).success == 0 || contains(rows(k).reason, 'runtime_cap')
            fprintf(fid, '\nIncomplete or failed run reason: `%s`.\n\n', ...
                char(rows(k).reason));
        end
    end
end

function fields = summary_fields()
    fields = {'case_name', 'Nx', 'Ny', 'num_steps_requested', ...
        'num_steps_completed', 'success', 'reason', 'conclusion', ...
        'runtime_total', 'runtime_per_step', ...
        'max_div_after_projection', 'min_q_margin', ...
        'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_failure_count', 'newton_failure_count', ...
        'max_newton_iterations', 'max_gmres_iterations', ...
        'threshold_pass'};
end

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_export_periodic_medium_grid_summary:OpenFailed', ...
            'could not open %s.', path);
    end
end

function value = runtime_per_step(total, steps)
    if isfinite(total) && isfinite(steps) && steps > 0
        value = total ./ steps;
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
