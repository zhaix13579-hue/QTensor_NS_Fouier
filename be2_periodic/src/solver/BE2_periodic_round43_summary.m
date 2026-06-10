function summary = BE2_periodic_round43_summary(case16long, case32ext, trend, archive43, exports, opts)
%BE2_PERIODIC_ROUND43_SUMMARY Write Round 43 high-level summary.
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    solver_opts = BE2_make_periodic_solver_options(opts);
    if exist(solver_opts.export_dir, 'dir') ~= 7
        mkdir(solver_opts.export_dir);
    end
    path = fullfile(solver_opts.export_dir, ...
        'periodic_solver_round43_summary.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_periodic_round43_summary:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver Round 43 Summary\n\n');
    fprintf(fid, 'The periodic BE2 solver remains a production-candidate ');
    fprintf(fid, 'workflow. It is not a fully production-validated solver.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, '## N16 Bounded Long Run\n\n');
    write_fields(fid, case16long, {'status', 'success', 'reason', ...
        'conclusion', 'num_steps_completed', 'runtime_total', ...
        'runtime_per_step', 'max_div_after_projection', 'min_q_margin'});
    fprintf(fid, '\n## N32 Capped Extended Smoke\n\n');
    write_fields(fid, case32ext, {'status', 'success', 'reason', ...
        'conclusion', 'num_steps_completed', 'runtime_total', ...
        'runtime_per_step', 'max_div_after_projection', 'min_q_margin'});
    fprintf(fid, '\n## Cross-Grid Trend\n\n');
    write_fields(fid, trend, {'conclusion', 'grid_levels', ...
        'runtime_per_step', 'max_div_after_projection', 'min_q_margin', ...
        'max_closure_iter', 'max_gmres_iterations'});
    fprintf(fid, '\n## Evidence Update\n\n');
    write_fields(fid, archive43, {'markdown_path', 'mat_path', ...
        'n16_bounded_long_run_status', 'n32_capped_extended_status', ...
        'cross_grid_trend_status', 'production_validated', ...
        'pressure_diagnostic_only'});
    fprintf(fid, '\n## Exports\n\n');
    write_fields(fid, exports, {'n16_bounded_long_summary_csv_path', ...
        'n32_capped_extended_summary_csv_path', ...
        'cross_grid_diagnostics_summary_csv_path', ...
        'combined_round43_summary_csv_path', ...
        'combined_round43_summary_md_path'});
    fprintf(fid, '\n## Limitations\n\n');
    fprintf(fid, '- Cross-grid diagnostics are not spatial convergence validation.\n');
    fprintf(fid, '- True long-time validation remains outside this round.\n');
    fprintf(fid, '- True large-grid validation remains outside this round.\n');
    fprintf(fid, '- Broad parameter validation remains outside this round.\n');
    fprintf(fid, '- Dirichlet/LGL validation remains outside this round.\n');

    summary = struct();
    summary.report_path = path;
    summary.n16_status = get_field(case16long, 'status', "");
    summary.n16_conclusion = get_field(case16long, 'conclusion', "");
    summary.n32_status = get_field(case32ext, 'status', "");
    summary.n32_conclusion = get_field(case32ext, 'conclusion', "");
    summary.trend_conclusion = get_field(trend, 'conclusion', "");
    summary.evidence_update_path = get_field(archive43, 'markdown_path', "");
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
