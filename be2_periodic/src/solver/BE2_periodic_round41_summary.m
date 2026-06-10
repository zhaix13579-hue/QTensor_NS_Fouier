function summary = BE2_periodic_round41_summary(longrun, case32, matrix, exports, opts)
%BE2_PERIODIC_ROUND41_SUMMARY Write bounded Round 41 summary report.
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    solver_opts = BE2_make_periodic_solver_options(opts);
    if exist(solver_opts.export_dir, 'dir') ~= 7
        mkdir(solver_opts.export_dir);
    end
    path = fullfile(solver_opts.export_dir, 'periodic_solver_round41_summary.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_periodic_round41_summary:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver Round 41 Summary\n\n');
    fprintf(fid, 'The periodic BE2 solver remains a bounded, ');
    fprintf(fid, 'restart-chain-tested, stress-matrix-tested, ');
    fprintf(fid, 'diagnostics-exportable production-candidate workflow. ');
    fprintf(fid, 'It is not a fully production-validated solver.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, '## Capped Long Run\n\n');
    write_fields(fid, longrun, {'success', 'reason', 'conclusion', ...
        'num_steps_completed', 'runtime_total', ...
        'max_div_after_projection', 'min_q_margin', ...
        'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_failure_count', 'newton_failure_count'});
    fprintf(fid, '\n## Manual N32 Status\n\n');
    write_fields(fid, case32, {'status', 'success', 'reason', ...
        'num_steps_completed', 'runtime_total'});
    fprintf(fid, '\n## Stress Matrix\n\n');
    write_fields(fid, matrix, {'conclusion', 'max_div_after_projection', ...
        'min_q_margin', 'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_reset_count', 'closure_line_search_failure_count', ...
        'closure_failure_count', 'newton_failure_count', 'runtime_total'});
    fprintf(fid, '\n## Exports\n\n');
    write_fields(fid, exports, {'long_run_summary_csv_path', ...
        'long_run_summary_md_path', 'long_run_diagnostics_csv_path', ...
        'stress_matrix_summary_csv_path', 'stress_matrix_summary_md_path'});
    fprintf(fid, '\n## Limitations\n\n');
    fprintf(fid, '- Long-time validation remains capped and bounded.\n');
    fprintf(fid, '- True large-grid validation remains outside this round.\n');
    fprintf(fid, '- Broad parameter validation remains outside this round.\n');
    fprintf(fid, '- Dirichlet/LGL validation remains outside this round.\n');
    summary = struct();
    summary.report_path = path;
    summary.longrun_conclusion = get_field(longrun, 'conclusion', "");
    summary.n32_status = get_field(case32, 'status', "");
    summary.matrix_conclusion = get_field(matrix, 'conclusion', "");
    summary.production_validated = false;
    summary.pressure_diagnostic_only = true;
end

function write_fields(fid, s, names)
    for k = 1:numel(names)
        fprintf(fid, '- `%s`: %s\n', names{k}, ...
            value_text(get_field(s, names{k}, [])));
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
