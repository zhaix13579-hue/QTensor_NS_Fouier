function summary = BE2_round47_safe_performance_report(eq, bench, jdiag, opts)
%BE2_ROUND47_SAFE_PERFORMANCE_REPORT Export Round 47 report bundle.
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    export_dir = get_value(opts, 'export_dir', default_export_dir());
    out_dir = fullfile(export_dir, 'round47');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end

    summary = struct();
    summary.equivalence_md = fullfile(out_dir, ...
        'safe_optimization_equivalence.md');
    summary.benchmark_csv = fullfile(out_dir, ...
        'safe_optimization_benchmark.csv');
    summary.benchmark_md = fullfile(out_dir, ...
        'safe_optimization_benchmark.md');
    summary.jvp_timing_csv = fullfile(out_dir, ...
        'jvp_component_timing_round47.csv');
    summary.jvp_timing_md = fullfile(out_dir, ...
        'jvp_component_timing_round47.md');
    summary.safe_performance_report = fullfile(out_dir, ...
        'safe_performance_report.md');
    summary.periodic_solver_round47_summary = fullfile(export_dir, ...
        'periodic_solver_round47_summary.md');

    write_equivalence_md(summary.equivalence_md, eq);
    write_benchmark_csv(summary.benchmark_csv, bench);
    write_benchmark_md(summary.benchmark_md, bench);
    write_jvp_csv(summary.jvp_timing_csv, jdiag);
    write_jvp_md(summary.jvp_timing_md, jdiag);
    write_safe_report(summary.safe_performance_report, eq, bench, jdiag);
    write_solver_summary(summary.periodic_solver_round47_summary, eq, bench, jdiag);
    summary.production_validated = false;
    summary.pressure_diagnostic_only = true;
end

function write_equivalence_md(path, eq)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 47 Safe Optimization Equivalence\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    write_fields(fid, eq, {'Nx', 'Ny', 'num_steps', 'success', ...
        'reason', 'q_l2', 'v_l2', 'combined_qv_l2', ...
        'p_zero_mean_l2', 'tolerance', 'pressure_diagnostic_only', ...
        'production_validated'});
end

function write_benchmark_csv(path, bench)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fields = {'name', 'success', 'equivalent_to_baseline', ...
        'runtime_total', 'runtime_per_step', 'jvp_apply_time', ...
        'residual_eval_time', 'closure_total_time', 'export_time', ...
        'speedup_vs_baseline', 'q_l2', 'v_l2', 'combined_qv_l2'};
    fprintf(fid, '%s\n', strjoin(fields, ','));
    for k = 1:numel(bench.rows)
        row = bench.rows(k);
        values = cell(1, numel(fields));
        for j = 1:numel(fields)
            values{j} = csv_value(get_field(row, fields{j}, []));
        end
        fprintf(fid, '%s\n', strjoin(values, ','));
    end
end

function write_benchmark_md(path, bench)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 47 Safe Optimization Benchmark\n\n');
    fprintf(fid, '- `conclusion`: %s\n', char(bench.conclusion));
    fprintf(fid, '- `production_validated`: 0\n');
    fprintf(fid, '- `pressure_diagnostic_only`: 1\n\n');
    fprintf(fid, '| case | success | equivalent | runtime_total | runtime_per_step | speedup_vs_baseline |\n');
    fprintf(fid, '| --- | --- | --- | --- | --- | --- |\n');
    for k = 1:numel(bench.rows)
        r = bench.rows(k);
        fprintf(fid, '| %s | %.16g | %.16g | %.16g | %.16g | %.16g |\n', ...
            char(r.name), double(r.success), ...
            double(r.equivalent_to_baseline), r.runtime_total, ...
            r.runtime_per_step, r.speedup_vs_baseline);
    end
end

function write_jvp_csv(path, jdiag)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fields = {'unpack_time', 'constant_operator_access_time', ...
        'q_component_apply_time', 'velocity_component_apply_time', ...
        'fft_derivative_time', 'closure_dependent_term_time', ...
        'core_apply_time', 'pack_time', 'total_time', 'call_count', ...
        'split_completeness'};
    fprintf(fid, '%s\n', strjoin(fields, ','));
    values = cell(1, numel(fields));
    for k = 1:numel(fields)
        values{k} = csv_value(get_field(jdiag, fields{k}, []));
    end
    fprintf(fid, '%s\n', strjoin(values, ','));
end

function write_jvp_md(path, jdiag)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 47 JVP Component Timing\n\n');
    fprintf(fid, 'The split is non-formula-changing and reports limitations honestly.\n\n');
    write_fields(fid, jdiag, {'unpack_time', ...
        'constant_operator_access_time', 'q_component_apply_time', ...
        'velocity_component_apply_time', 'fft_derivative_time', ...
        'closure_dependent_term_time', 'core_apply_time', 'pack_time', ...
        'total_time', 'call_count', 'split_completeness'});
end

function write_safe_report(path, eq, bench, jdiag)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 47 Safe Performance Report\n\n');
    fprintf(fid, 'The periodic BE2 solver is a medium-grid-bounded, ');
    fprintf(fid, 'resumable, passively-profiled, safe-performance-prototype-equipped ');
    fprintf(fid, 'production-candidate workflow.\n\n');
    fprintf(fid, 'It is not fully production-validated.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, '- `optimization_equivalence`: %s\n', char(eq.reason));
    fprintf(fid, '- `benchmark_conclusion`: %s\n', char(bench.conclusion));
    fprintf(fid, '- `jvp_split_completeness`: %s\n', char(jdiag.split_completeness));
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n\n');
    fprintf(fid, '## Default-Off Flags\n\n');
    fprintf(fid, '- `use_safe_performance_prototype`\n');
    fprintf(fid, '- `use_constant_spectral_cache`\n');
    fprintf(fid, '- `use_shape_only_buffers`\n');
    fprintf(fid, '- `use_batch_export`\n');
    fprintf(fid, '- `profile_jvp_component_terms`\n');
end

function write_solver_summary(path, eq, bench, jdiag)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver Round 47 Summary\n\n');
    fprintf(fid, 'The periodic BE2 solver is a medium-grid-bounded, ');
    fprintf(fid, 'resumable, passively-profiled, safe-performance-prototype-equipped ');
    fprintf(fid, 'production-candidate workflow.\n\n');
    fprintf(fid, 'It is not fully production-validated.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n');
    fprintf(fid, '- `safe_optimization_equivalence`: %s\n', char(eq.reason));
    fprintf(fid, '- `benchmark_conclusion`: %s\n', char(bench.conclusion));
    fprintf(fid, '- `jvp_split_completeness`: %s\n', char(jdiag.split_completeness));
end

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_round47_safe_performance_report:OpenFailed', ...
            'could not open %s.', path);
    end
end

function write_fields(fid, s, fields)
    for k = 1:numel(fields)
        fprintf(fid, '- `%s`: %s\n', fields{k}, ...
            value_text(get_field(s, fields{k}, [])));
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
