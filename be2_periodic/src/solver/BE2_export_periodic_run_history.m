function exports = BE2_export_periodic_run_history(result, run_info, opts)
%BE2_EXPORT_PERIODIC_RUN_HISTORY Export compact history and run diagnostics.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    if exist(opts.export_dir, 'dir') ~= 7
        mkdir(opts.export_dir);
    end

    base = char(opts.history_csv_basename);
    exports = struct();
    exports.history_csv_path = fullfile(opts.export_dir, [base '.csv']);
    exports.history_md_path = fullfile(opts.export_dir, [base '.md']);
    exports.run_info_md_path = fullfile(opts.export_dir, 'periodic_solver_run_info.md');
    exports.pressure_diagnostic_only = true;
    exports.saved_heavy_blocks = false;

    fields = history_fields();
    write_history_csv(exports.history_csv_path, result.history, fields);
    write_history_md(exports.history_md_path, result.history, fields);
    write_run_info_md(exports.run_info_md_path, run_info);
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

function write_history_csv(path, history, fields)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_export_periodic_run_history:OpenFailed', ...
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

function write_history_md(path, history, fields)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_export_periodic_run_history:OpenFailed', ...
            'could not open %s for writing.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver History\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, '| %s |\n', strjoin(fields, ' | '));
    fprintf(fid, '| %s |\n', strjoin(repmat({'---'}, 1, numel(fields)), ' | '));
    for k = 1:numel(history)
        values = cell(1, numel(fields));
        for j = 1:numel(fields)
            values{j} = md_value(get_field(history(k), fields{j}, NaN));
        end
        fprintf(fid, '| %s |\n', strjoin(values, ' | '));
    end
end

function write_run_info_md(path, run_info)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_export_periodic_run_history:OpenFailed', ...
            'could not open %s for writing.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver Run Info\n\n');
    fprintf(fid, 'Status: production-candidate periodic run. ');
    fprintf(fid, 'This is not a fully production-validated simulation.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    names = fieldnames(run_info);
    for k = 1:numel(names)
        fprintf(fid, '- `%s`: %s\n', names{k}, md_value(run_info.(names{k})));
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
