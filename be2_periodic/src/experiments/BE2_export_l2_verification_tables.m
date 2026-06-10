function exports = BE2_export_l2_verification_tables(report, opts)
%BE2_EXPORT_L2_VERIFICATION_TABLES Export Round 35 L2 verification tables.
%   Reporting/export-only helper.  It does not modify numerical formulas,
%   residuals, JVPs, startup solvers, or production paths.
    if nargin < 1 || isempty(report)
        report = BE2_complete_scheme_full_parameter_startup_L2_experiment(struct());
    end
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    out_dir = get_output_dir(opts);
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end

    case_reports = complete_case_reports(report);
    acceptances = acceptance_reports(report, case_reports);

    primary_error_table = make_primary_error_table(case_reports);
    primary_order_table = make_primary_order_table(case_reports);
    acceptance_table = make_acceptance_table(case_reports, acceptances);
    pressure_diagnostic_table = make_pressure_table(case_reports);
    solver_diagnostic_table = make_solver_table(case_reports);

    exports = struct();
    exports.experiment_only = true;
    exports.source = 'round35_l2_verification_reporting_export';
    exports.output_dir = out_dir;
    exports.primary_error_table = primary_error_table;
    exports.primary_order_table = primary_order_table;
    exports.acceptance_table = acceptance_table;
    exports.pressure_diagnostic_table = pressure_diagnostic_table;
    exports.solver_diagnostic_table = solver_diagnostic_table;
    exports.pressure_diagnostic_only = true;
    exports.primary_combined_excludes_pressure = true;

    exports.paths = struct();
    exports.paths.primary_error_csv = fullfile(out_dir, 'l2_verification_primary_errors_table.csv');
    exports.paths.primary_order_csv = fullfile(out_dir, 'l2_verification_primary_orders_table.csv');
    exports.paths.acceptance_csv = fullfile(out_dir, 'l2_verification_acceptance_table.csv');
    exports.paths.pressure_csv = fullfile(out_dir, 'l2_verification_pressure_diagnostics_table.csv');
    exports.paths.solver_csv = fullfile(out_dir, 'l2_verification_solver_diagnostics_table.csv');
    exports.paths.primary_error_md = fullfile(out_dir, 'l2_verification_primary_errors_table.md');
    exports.paths.primary_order_md = fullfile(out_dir, 'l2_verification_primary_orders_table.md');
    exports.paths.acceptance_md = fullfile(out_dir, 'l2_verification_acceptance_table.md');
    exports.paths.pressure_md = fullfile(out_dir, 'l2_verification_pressure_diagnostics_table.md');
    exports.paths.solver_md = fullfile(out_dir, 'l2_verification_solver_diagnostics_table.md');

    write_table_pair(primary_error_table, exports.paths.primary_error_csv, ...
        exports.paths.primary_error_md, 'Primary L2 Error Table');
    write_table_pair(primary_order_table, exports.paths.primary_order_csv, ...
        exports.paths.primary_order_md, 'Primary L2 Order Table');
    write_table_pair(acceptance_table, exports.paths.acceptance_csv, ...
        exports.paths.acceptance_md, 'Primary L2 Acceptance Table');
    write_table_pair(pressure_diagnostic_table, exports.paths.pressure_csv, ...
        exports.paths.pressure_md, 'Pressure Diagnostic-Only Table');
    write_table_pair(solver_diagnostic_table, exports.paths.solver_csv, ...
        exports.paths.solver_md, 'Solver And Projection Diagnostics Table');
end

function T = make_primary_error_table(case_reports)
    rows = {};
    for c = 1:numel(case_reports)
        r = case_reports(c);
        for k = 1:numel(r.dt_list)
            rows(end + 1, :) = {char(r.case_name), r.Nx, r.Ny, r.T, ...
                r.ntime_list(k), r.dt_list(k), r.errors.q_l2(k), ...
                r.errors.v_l2(k), r.errors.vtilde_l2(k), ...
                r.errors.combined_qv_l2(k)}; %#ok<AGROW>
        end
    end
    T = cell2table(rows, 'VariableNames', {'case_name', 'Nx', 'Ny', 'T', ...
        'ntime', 'dt', 'q_l2', 'v_l2', 'vtilde_l2', 'combined_qv_l2'});
end

function T = make_primary_order_table(case_reports)
    rows = {};
    for c = 1:numel(case_reports)
        r = case_reports(c);
        for k = 1:max(0, numel(r.dt_list) - 1)
            pair = sprintf('%.12g_to_%.12g', r.dt_list(k), r.dt_list(k + 1));
            rows(end + 1, :) = {char(r.case_name), r.Nx, r.Ny, r.T, pair, ...
                value_at(r.orders.q_l2, k), value_at(r.orders.v_l2, k), ...
                value_at(r.orders.vtilde_l2, k), ...
                value_at(r.orders.combined_qv_l2, k)}; %#ok<AGROW>
        end
    end
    T = cell2table(rows, 'VariableNames', {'case_name', 'Nx', 'Ny', 'T', ...
        'dt_pair', 'q_l2_order', 'v_l2_order', 'vtilde_l2_order', ...
        'combined_qv_l2_order'});
end

function T = make_acceptance_table(case_reports, acceptances)
    rows = cell(numel(case_reports), 9);
    for c = 1:numel(case_reports)
        a = acceptances{c};
        rows(c, :) = {char(case_reports(c).case_name), ...
            logical(a.primary_L2_pass), logical(a.q_L2_pass), ...
            logical(a.v_L2_pass), logical(a.combined_qv_L2_pass), ...
            a.last_valid_orders.q_l2, a.last_valid_orders.v_l2, ...
            a.last_valid_orders.combined_qv_l2, char(a.reason)};
    end
    T = cell2table(rows, 'VariableNames', {'case_name', 'primary_L2_pass', ...
        'q_L2_pass', 'v_L2_pass', 'combined_qv_L2_pass', ...
        'last_valid_order_q', 'last_valid_order_v', ...
        'last_valid_order_combined_qv', 'reason'});
end

function T = make_pressure_table(case_reports)
    rows = {};
    for c = 1:numel(case_reports)
        r = case_reports(c);
        for k = 1:numel(r.dt_list)
            if k == 1
                p_order = NaN;
                gp_order = NaN;
            else
                p_order = value_at(r.orders.p_zero_mean_l2, k - 1);
                gp_order = value_at(r.orders.gradp_l2, k - 1);
            end
            rows(end + 1, :) = {char(r.case_name), r.dt_list(k), ...
                r.errors.p_zero_mean_l2(k), r.errors.gradp_l2(k), ...
                p_order, gp_order, true}; %#ok<AGROW>
        end
    end
    T = cell2table(rows, 'VariableNames', {'case_name', 'dt', ...
        'p_zero_mean_l2', 'gradp_l2', 'p_zero_mean_order', ...
        'gradp_order', 'diagnostic_only'});
end

function T = make_solver_table(case_reports)
    rows = cell(numel(case_reports), 7);
    for c = 1:numel(case_reports)
        r = case_reports(c);
        rows(c, :) = {char(r.case_name), r.max_div_after_projection, ...
            r.q_margin_summary.min_distance_to_lower, ...
            r.max_qbar_projection_count, r.max_forcing_projection_count, ...
            all(r.solver_success(:)), r.max_residual_reduction_ratio};
    end
    T = cell2table(rows, 'VariableNames', {'case_name', ...
        'max_div_after_projection', 'min_q_distance_to_lower', ...
        'max_qbar_projection_count', 'max_forcing_projection_count', ...
        'solver_success_all', 'max_residual_reduction_ratio'});
end

function reports = complete_case_reports(report)
    if isfield(report, 'complete_scheme_cases') && ~isempty(report.complete_scheme_cases)
        reports = report.complete_scheme_cases;
    else
        reports = report;
    end
end

function accepts = acceptance_reports(report, case_reports)
    accepts = cell(1, numel(case_reports));
    if isfield(report, 'acceptances') && numel(report.acceptances) == numel(case_reports)
        accepts = report.acceptances;
    elseif isfield(report, 'acceptance') && numel(case_reports) == 1
        accepts{1} = report.acceptance;
    else
        for k = 1:numel(case_reports)
            accepts{k} = BE2_l2_order_acceptance_check(case_reports(k), struct());
        end
    end
end

function write_table_pair(T, csv_path, md_path, title)
    writetable(T, csv_path);
    write_markdown_table(T, md_path, title);
end

function write_markdown_table(T, path, title)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_export_l2_verification_tables:CannotWriteMarkdown', ...
            'failed to open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# %s\n\n', title);
    names = T.Properties.VariableNames;
    fprintf(fid, '|');
    for k = 1:numel(names)
        fprintf(fid, ' %s |', names{k});
    end
    fprintf(fid, '\n|');
    for k = 1:numel(names)
        fprintf(fid, ' --- |');
    end
    fprintf(fid, '\n');
    for r = 1:height(T)
        fprintf(fid, '|');
        for c = 1:numel(names)
            fprintf(fid, ' %s |', value_to_text(T{r, c}));
        end
        fprintf(fid, '\n');
    end
end

function text = value_to_text(value)
    if iscell(value)
        value = value{1};
    end
    if isstring(value)
        text = char(value);
    elseif ischar(value)
        text = value;
    elseif islogical(value)
        text = char(string(value));
    elseif isnumeric(value)
        if isscalar(value)
            if isnan(value)
                text = 'NaN';
            else
                text = sprintf('%.10g', value);
            end
        else
            text = mat2str(value, 6);
        end
    else
        text = '<unsupported>';
    end
end

function value = value_at(x, idx)
    value = NaN;
    if numel(x) >= idx
        value = x(idx);
    end
end

function out_dir = get_output_dir(opts)
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    out_dir = fullfile(root, 'reports');
    if isstruct(opts) && isfield(opts, 'l2_export_output_dir') && ...
            ~isempty(opts.l2_export_output_dir)
        out_dir = opts.l2_export_output_dir;
    end
end
