function summary = BE2_periodic_round44_summary(profile, resumable, ...
        trend32, scaling, rec, opts)
%BE2_PERIODIC_ROUND44_SUMMARY Write Round 44 high-level summary.
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    solver_opts = BE2_make_periodic_solver_options(opts);
    if exist(solver_opts.export_dir, 'dir') ~= 7
        mkdir(solver_opts.export_dir);
    end
    path = fullfile(solver_opts.export_dir, ...
        'periodic_solver_round44_summary.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_periodic_round44_summary:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver Round 44 Summary\n\n');
    fprintf(fid, 'The periodic BE2 solver remains a profiled, resumable ');
    fprintf(fid, 'production-candidate workflow. It is not fully ');
    fprintf(fid, 'production-validated.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');

    fprintf(fid, '## Profiled Run\n\n');
    write_fields(fid, profile, {'case_name', 'success', 'reason', ...
        'conclusion', 'Nx', 'Ny', 'num_steps_completed', ...
        'runtime_total', 'runtime_per_step', 'hotspot_summary'});
    fprintf(fid, '\n## Timing By Stage\n\n');
    write_stage_fields(fid, get_field(profile, 'timing_by_stage', struct()));

    fprintf(fid, '\n## N32 Resumable Long Run\n\n');
    write_fields(fid, resumable, {'case_name', 'success', 'reason', ...
        'conclusion', 'total_steps_completed', 'segment_count', ...
        'runtime_total', 'runtime_per_step', 'max_div_after_projection', ...
        'min_q_margin'});

    fprintf(fid, '\n## Saved N32 Trend Reader\n\n');
    write_fields(fid, trend32, {'source_file_count', 'run_count', ...
        'closure_failure_count_total', 'newton_failure_count_total', ...
        'conclusion'});

    fprintf(fid, '\n## Runtime Scaling\n\n');
    write_fields(fid, scaling, {'grid_levels', 'runtime_per_step', ...
        'runtime_ratio', 'hotspot_rank', 'conclusion'});

    fprintf(fid, '\n## Hotspot Recommendations\n\n');
    fprintf(fid, '- `forbidden_recommendations_detected`: %.16g\n', ...
        double(get_field(rec, 'forbidden_recommendations_detected', NaN)));
    fprintf(fid, '- `next_round_candidate`: %s\n', ...
        char(get_field(rec, 'next_round_candidate', "")));

    fprintf(fid, '\n## Limitations\n\n');
    fprintf(fid, '- Profiling is mostly outer-wrapper timing in this round.\n');
    fprintf(fid, '- Runtime scaling is bounded evidence, not benchmark-stable ');
    fprintf(fid, 'production scaling.\n');
    fprintf(fid, '- The resumable n32 run is not true long-time validation.\n');
    fprintf(fid, '- True large-grid, broad parameter, and Dirichlet/LGL ');
    fprintf(fid, 'validations remain outside this round.\n');

    summary = struct();
    summary.report_path = path;
    summary.profile_conclusion = get_field(profile, 'conclusion', "");
    summary.resumable_conclusion = get_field(resumable, 'conclusion', "");
    summary.trend32_conclusion = get_field(trend32, 'conclusion', "");
    summary.scaling_conclusion = get_field(scaling, 'conclusion', "");
    summary.production_validated = false;
    summary.pressure_diagnostic_only = true;
end

function write_fields(fid, s, names)
    for k = 1:numel(names)
        fprintf(fid, '- `%s`: %s\n', names{k}, ...
            value_text(get_field(s, names{k}, [])));
    end
end

function write_stage_fields(fid, s)
    if ~isstruct(s)
        return;
    end
    names = fieldnames(s);
    for k = 1:numel(names)
        fprintf(fid, '- `%s`: %s\n', names{k}, value_text(s.(names{k})));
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
            out = mat2str(double(value(:))', 8);
        end
    elseif isstring(value) || ischar(value)
        out = strjoin(cellstr(string(value(:))), ', ');
    else
        out = '';
    end
end
