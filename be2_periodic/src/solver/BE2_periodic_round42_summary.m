function summary = BE2_periodic_round42_summary(case32, long2, status, archive, exports, opts)
%BE2_PERIODIC_ROUND42_SUMMARY Write Round 42 high-level summary.
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    solver_opts = BE2_make_periodic_solver_options(opts);
    if exist(solver_opts.export_dir, 'dir') ~= 7
        mkdir(solver_opts.export_dir);
    end
    path = fullfile(solver_opts.export_dir, ...
        'periodic_solver_round42_summary.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_periodic_round42_summary:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver Round 42 Summary\n\n');
    fprintf(fid, 'The periodic BE2 solver remains a production-candidate ');
    fprintf(fid, 'workflow. It is not a fully production-validated solver.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, '## N32 Archive Case\n\n');
    write_fields(fid, case32, {'status', 'success', 'reason', ...
        'conclusion', 'num_steps_completed', 'runtime_total', ...
        'max_div_after_projection', 'min_q_margin'});
    fprintf(fid, '\n## Extended Bounded Long Run\n\n');
    write_fields(fid, long2, {'success', 'reason', 'conclusion', ...
        'num_steps_completed', 'runtime_total', ...
        'max_div_after_projection', 'min_q_margin'});
    fprintf(fid, '\n## Multi-Round Status\n\n');
    write_fields(fid, status, {'source_file_count', 'success_count', ...
        'failure_count', 'runtime_cap_count', 'n32_status', ...
        'long_run_status', 'stress_matrix_status'});
    fprintf(fid, '\n## Evidence Archive\n\n');
    write_fields(fid, archive, {'markdown_path', 'mat_path', ...
        'production_validated', 'pressure_diagnostic_only'});
    fprintf(fid, '\n## Exports\n\n');
    write_fields(fid, exports, {'n32_summary_csv_path', ...
        'extended_longrun_summary_csv_path', ...
        'combined_round42_summary_csv_path', ...
        'combined_round42_summary_md_path'});
    fprintf(fid, '\n## Limitations\n\n');
    fprintf(fid, '- True long-time validation remains outside this round.\n');
    fprintf(fid, '- True large-grid validation remains outside this round.\n');
    fprintf(fid, '- Broad parameter validation remains outside this round.\n');
    fprintf(fid, '- Dirichlet/LGL validation remains outside this round.\n');

    summary = struct();
    summary.report_path = path;
    summary.n32_status = get_field(case32, 'status', "");
    summary.n32_conclusion = get_field(case32, 'conclusion', "");
    summary.long_run_conclusion = get_field(long2, 'conclusion', "");
    summary.multi_round_status_path = get_field(status, 'report_path', "");
    summary.evidence_archive_path = get_field(archive, 'markdown_path', "");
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
