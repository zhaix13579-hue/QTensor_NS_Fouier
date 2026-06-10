function summary = BE2_round46_performance_preparation_report(report, opts)
%BE2_ROUND46_PERFORMANCE_PREPARATION_REPORT Export Round 46 reports.
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    export_dir = get_value(opts, 'export_dir', default_export_dir());
    out_dir = fullfile(export_dir, 'round46');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end

    summary = struct();
    summary.jvp_gmres_allocation_audit = fullfile(out_dir, ...
        'jvp_gmres_allocation_audit.md');
    summary.jvp_substage_timing = fullfile(out_dir, ...
        'jvp_substage_timing.csv');
    summary.spectral_operator_reuse_audit = fullfile(out_dir, ...
        'spectral_operator_reuse_audit.md');
    summary.cache_on_off_equivalence = fullfile(out_dir, ...
        'cache_on_off_equivalence.md');
    summary.performance_preparation_summary = fullfile(out_dir, ...
        'performance_preparation_summary.md');
    summary.periodic_solver_round46_summary = fullfile(export_dir, ...
        'periodic_solver_round46_summary.md');

    write_allocation_md(summary.jvp_gmres_allocation_audit, report);
    write_substage_csv(summary.jvp_substage_timing, ...
        report.jvp_substage_timing);
    write_reuse_md(summary.spectral_operator_reuse_audit, report);
    write_equivalence_md(summary.cache_on_off_equivalence, ...
        report.cache_equivalence_summary);
    write_summary_md(summary.performance_preparation_summary, report);
    write_solver_summary_md(summary.periodic_solver_round46_summary, report);

    summary.production_validated = false;
    summary.pressure_diagnostic_only = true;
end

function write_allocation_md(path, report)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_round46_performance_preparation_report:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    audit = report.gmres_matvec_audit;
    fprintf(fid, '# Round 46 JVP/GMRES Allocation Audit\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    write_fields(fid, audit, {'grid_size', 'num_matvec_calls', ...
        'mean_jvp_apply_time', 'max_jvp_apply_time', ...
        'estimated_temp_array_count', 'pack_unpack_count', ...
        'repeated_operator_build_count', ...
        'repeated_fft_wavenumber_build_count', ...
        'repeated_closure_block_build_count', ...
        'forbidden_candidates_detected', 'pressure_diagnostic_only', ...
        'production_validated'});
    fprintf(fid, '\n## Safe Candidates\n\n');
    write_string_list(fid, audit.safe_candidates);
    fprintf(fid, '\n## Notes\n\n');
    write_string_list(fid, audit.notes);
end

function write_substage_csv(path, sub)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_round46_performance_preparation_report:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fields = {'unpack_time', 'q_part_time', 'velocity_part_time', ...
        'gradient_fft_time', 'divergence_fft_time', ...
        'closure_term_time', 'chemical_potential_term_time', ...
        'mobility_term_time', 'stress_term_time', 'core_apply_time', ...
        'pack_time', 'total_time', 'call_count'};
    fprintf(fid, '%s\n', strjoin(fields, ','));
    values = cell(1, numel(fields));
    for k = 1:numel(fields)
        values{k} = sprintf('%.16g', double(get_field(sub, fields{k}, 0)));
    end
    fprintf(fid, '%s\n', strjoin(values, ','));
end

function write_reuse_md(path, report)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_round46_performance_preparation_report:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    reuse = report.spectral_reuse_audit;
    fprintf(fid, '# Round 46 Spectral Operator Reuse Audit\n\n');
    fprintf(fid, '- `recommendation`: %s\n', char(reuse.recommendation));
    fprintf(fid, '- `grid_size`: %s\n\n', mat2str(reuse.grid_size));
    fprintf(fid, '## Cacheable Items\n\n');
    write_string_list(fid, reuse.cacheable_items);
    fprintf(fid, '\n## Non-Cacheable Items\n\n');
    write_string_list(fid, reuse.non_cacheable_items);
    fprintf(fid, '\n## State-Dependent Items\n\n');
    write_string_list(fid, reuse.state_dependent_items);
    fprintf(fid, '\n## Safety Notes\n\n');
    write_string_list(fid, reuse.safety_notes);
end

function write_equivalence_md(path, eq)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_round46_performance_preparation_report:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 46 Cache On/Off Equivalence\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, 'The cache/preallocation prototype is default-off.\n\n');
    write_fields(fid, eq, {'Nx', 'Ny', 'num_steps', 'success', ...
        'reason', 'q_l2', 'v_l2', 'combined_qv_l2', ...
        'p_zero_mean_l2', 'tolerance', 'use_safe_cache_default', ...
        'use_preallocation_buffers_default', 'pressure_diagnostic_only', ...
        'production_validated'});
end

function write_summary_md(path, report)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_round46_performance_preparation_report:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 46 Performance Preparation Summary\n\n');
    fprintf(fid, 'The periodic BE2 solver is a medium-grid-bounded, ');
    fprintf(fid, 'resumable, passively-profiled, performance-audited ');
    fprintf(fid, 'production-candidate workflow.\n\n');
    fprintf(fid, 'It is not fully production-validated.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    write_fields(fid, report, {'success', 'reason', 'conclusion', 'Nx', ...
        'Ny', 'num_steps_completed', 'runtime_total', ...
        'runtime_per_step', 'forbidden_candidates_detected', ...
        'pressure_diagnostic_only', 'production_validated'});
    fprintf(fid, '\n## JVP Substage Timing\n\n');
    write_fields(fid, report.jvp_substage_timing, {'unpack_time', ...
        'core_apply_time', 'pack_time', 'total_time', 'call_count', ...
        'fine_internal_split_partial'});
    fprintf(fid, '\n`fine internal JVP split remains partial`.\n\n');
    fprintf(fid, '## Candidate Classification\n\n');
    fprintf(fid, '### A. Can Implement Next Round\n\n');
    write_string_list(fid, report.safe_candidates);
    fprintf(fid, '\n### B. Needs More Audit\n\n');
    write_string_list(fid, report.needs_more_audit_candidates);
    fprintf(fid, '\n### C. Forbidden\n\n');
    write_string_list(fid, report.forbidden_candidates);
end

function write_solver_summary_md(path, report)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_round46_performance_preparation_report:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver Round 46 Summary\n\n');
    fprintf(fid, 'The periodic BE2 solver is a medium-grid-bounded, ');
    fprintf(fid, 'resumable, passively-profiled, performance-audited ');
    fprintf(fid, 'production-candidate workflow.\n\n');
    fprintf(fid, 'It is not fully production-validated.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n');
    fprintf(fid, '- `formula_change`: false\n');
    fprintf(fid, '- `conclusion`: %s\n', char(report.conclusion));
    fprintf(fid, '- `cache_equivalence_reason`: %s\n', ...
        char(report.cache_equivalence_summary.reason));
    fprintf(fid, '- `spectral_reuse_recommendation`: %s\n', ...
        char(report.spectral_reuse_audit.recommendation));
    fprintf(fid, '- `fine_internal_JVP_split`: partial\n');
end

function write_fields(fid, s, fields)
    for k = 1:numel(fields)
        fprintf(fid, '- `%s`: %s\n', fields{k}, ...
            value_text(get_field(s, fields{k}, [])));
    end
end

function write_string_list(fid, values)
    values = string(values);
    for k = 1:numel(values)
        fprintf(fid, '- %s\n', char(values(k)));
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

function out = default_export_dir()
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    out = fullfile(root, 'reports');
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
