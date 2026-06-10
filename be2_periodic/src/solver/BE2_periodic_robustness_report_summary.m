function summary = BE2_periodic_robustness_report_summary(chain, sweep, stress, status, opts)
%BE2_PERIODIC_ROBUSTNESS_REPORT_SUMMARY Write Round 40 robustness report.
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    solver_opts = BE2_make_periodic_solver_options(opts);
    if exist(solver_opts.export_dir, 'dir') ~= 7
        mkdir(solver_opts.export_dir);
    end
    path = fullfile(solver_opts.export_dir, ...
        'periodic_solver_robustness_round40.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_periodic_robustness_report_summary:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));

    fprintf(fid, '# Periodic Solver Robustness Round 40\n\n');
    fprintf(fid, 'The periodic BE2 solver remains a production-candidate ');
    fprintf(fid, 'workflow with bounded restart, export, and robustness smoke ');
    fprintf(fid, 'coverage. It is not yet a fully production-validated solver ');
    fprintf(fid, 'because long-time, large-grid, broad parameter, and ');
    fprintf(fid, 'Dirichlet/LGL validations remain outside the completed scope.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');

    fprintf(fid, '## Multi-Restart Chain\n\n');
    write_struct_fields(fid, chain, {'success', 'reason', 'num_segments', ...
        'q_l2', 'v_l2', 'combined_qv_l2', 'p_zero_mean_l2', ...
        'max_div_after_projection', 'min_q_margin', ...
        'closure_failure_count', 'newton_failure_count'});

    fprintf(fid, '\n## Compact Parameter Sweep\n\n');
    write_struct_fields(fid, sweep, {'conclusion', 'max_div_after_projection', ...
        'min_q_margin', 'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_failure_count', 'newton_failure_count', 'runtime_total'});

    fprintf(fid, '\n## Closure And Newton Stress Suite\n\n');
    write_struct_fields(fid, stress, {'conclusion', 'max_closure_iter', ...
        'max_closure_grad_norm', 'closure_reset_count', ...
        'closure_line_search_failure_count', 'closure_failure_count', ...
        'newton_failure_count', 'min_q_margin', ...
        'max_div_after_projection', 'runtime_total'});

    fprintf(fid, '\n## Optional Manual N32 Status\n\n');
    if isfield(opts, 'n32_status')
        fprintf(fid, '- `n32_status`: %s\n', value_text(opts.n32_status));
    else
        fprintf(fid, '- `n32_status`: not_run_by_default\n');
    end

    fprintf(fid, '\n## Saved-Result Status Reader\n\n');
    write_struct_fields(fid, status, {'success_count', 'failure_count', ...
        'max_div_after_projection', 'min_q_margin', ...
        'closure_failure_count', 'newton_failure_count', ...
        'production_validated', 'pressure_diagnostic_only'});

    fprintf(fid, '\n## Maturity Status\n\n');
    fprintf(fid, '- `periodic_solver_status`: production_candidate_periodic_solver\n');
    fprintf(fid, '- `production_validated`: false\n');

    fprintf(fid, '\n## Limitations\n\n');
    fprintf(fid, '- Long-time validation remains outside this round.\n');
    fprintf(fid, '- Large-grid validation remains outside this round.\n');
    fprintf(fid, '- Broad parameter validation remains outside this round.\n');
    fprintf(fid, '- Dirichlet/LGL validation remains outside this round.\n');

    fprintf(fid, '\n## Next Recommendations\n\n');
    fprintf(fid, '- Add longer bounded restart chains with explicit runtime caps.\n');
    fprintf(fid, '- Add optional manual n=32/n=64 smoke scripts outside the full suite.\n');
    fprintf(fid, '- Extend saved-artifact status reading to richer run bundles.\n');

    summary = struct();
    summary.report_path = path;
    summary.chain_success = get_field(chain, 'success', false);
    summary.sweep_conclusion = get_field(sweep, 'conclusion', "");
    summary.stress_conclusion = get_field(stress, 'conclusion', "");
    summary.status_source_count = numel(get_field(status, 'source_files', []));
    summary.production_validated = false;
    summary.pressure_diagnostic_only = true;
end

function write_struct_fields(fid, s, names)
    for k = 1:numel(names)
        name = names{k};
        fprintf(fid, '- `%s`: %s\n', name, value_text(get_field(s, name, [])));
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
