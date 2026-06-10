function summary = BE2_round49_performance_report(eq, bench, display, opts)
%BE2_ROUND49_PERFORMANCE_REPORT Export Round 49 report bundle.
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    export_dir = get_value(opts, 'export_dir', default_export_dir());
    out_dir = fullfile(export_dir, 'round49');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end

    closure_audit = get_field(eq, 'closure_audit', []);
    if isempty(closure_audit)
        closure_audit = BE2_closure_parfor_equivalence_audit(opts);
    end
    pointwise_audit = get_field(eq, 'pointwise_audit', []);
    if isempty(pointwise_audit)
        pointwise_audit = BE2_jvp_pointwise_block_equivalence_audit(opts);
    end
    cache_summary = make_cache_summary(opts);

    summary = struct();
    summary.closure_parfor_equivalence = fullfile(out_dir, ...
        'closure_parfor_equivalence.md');
    summary.step_local_cache_summary = fullfile(out_dir, ...
        'step_local_cache_summary.md');
    summary.newton_local_jvp_cache_summary = fullfile(out_dir, ...
        'newton_local_jvp_cache_summary.md');
    summary.pointwise_block_jvp_equivalence = fullfile(out_dir, ...
        'pointwise_block_jvp_equivalence.md');
    summary.combined_optimization_equivalence = fullfile(out_dir, ...
        'combined_optimization_equivalence.md');
    summary.optimization_benchmark_csv = fullfile(out_dir, ...
        'optimization_benchmark.csv');
    summary.optimization_benchmark_md = fullfile(out_dir, ...
        'optimization_benchmark.md');
    summary.optimization_efficiency_display_md = display.md_path;
    summary.optimization_efficiency_display_csv = display.csv_path;
    summary.optimization_efficiency_display_tex = display.tex_path;
    summary.performance_report = fullfile(out_dir, 'performance_report.md');
    summary.periodic_solver_round49_summary = fullfile(export_dir, ...
        'periodic_solver_round49_summary.md');

    write_closure_md(summary.closure_parfor_equivalence, closure_audit);
    write_step_cache_md(summary.step_local_cache_summary, cache_summary);
    write_newton_cache_md(summary.newton_local_jvp_cache_summary, ...
        cache_summary);
    write_pointwise_md(summary.pointwise_block_jvp_equivalence, ...
        pointwise_audit);
    copy_or_write_equivalence(summary.combined_optimization_equivalence, eq);
    copy_or_write_benchmark(summary.optimization_benchmark_csv, ...
        summary.optimization_benchmark_md, bench);
    write_performance_report(summary.performance_report, eq, bench, ...
        display, closure_audit, pointwise_audit, cache_summary);
    write_solver_summary(summary.periodic_solver_round49_summary, eq, ...
        bench, display);
    summary.production_validated = false;
    summary.pressure_diagnostic_only = true;
    summary.preconditioner_deferred = true;
end

function s = make_cache_summary(opts)
    opts = BE2_make_periodic_solver_options(opts);
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    cache = BE2_make_step_local_cache(state0, ops, params, opts);
    reused = BE2_update_step_local_cache(cache, state0, ops, params, opts);
    U0 = BE2_initial_guess_second_order(state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, ops, params, opts);
    jcache = BE2_make_newton_local_jvp_cache(U0, cache, ops, params, opts);
    invalid = BE2_invalidate_newton_local_jvp_cache(jcache, ...
        "newton_base_state_changed");
    s = struct();
    s.step_cache_valid = cache.valid;
    s.step_cache_reused_same_dependency = reused.reused;
    s.step_cache_dependency_hash_exists = strlength(cache.dependency_hash) > 0;
    s.step_cache_scope = cache.scope;
    s.step_cache_invalidation_rule = cache.invalidation_rule;
    s.has_qbar = isfield(cache, 'qbar');
    s.has_closure_m4P = isfield(cache.closure, 'm4P');
    s.has_closure_B = isfield(cache.closure, 'B');
    s.has_closure_Q4 = isfield(cache.closure, 'Q4');
    s.has_qbar_derivatives = isfield(cache, 'qbar_derivatives');
    s.has_old_state_derivatives = isfield(cache, 'old_state_derivatives');
    s.newton_cache_valid = jcache.valid;
    s.newton_dependency_hash_exists = strlength(jcache.dependency_hash) > 0;
    s.newton_cache_scope = jcache.scope;
    s.newton_invalidation_rule = jcache.invalidation_rule;
    s.newton_invalidated_flag = ~invalid.valid;
    s.cached_jvp_result_empty = isempty(jcache.cached_jvp_result);
    s.cached_krylov_vectors_empty = isempty(jcache.cached_krylov_vectors);
    s.pressure_diagnostic_only = true;
    s.production_validated = false;
end

function write_closure_md(path, audit)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 49 Closure Parfor Equivalence\n\n');
    write_fields(fid, audit, {'success', 'reason', 'backend_used', ...
        'worker_count', 'serial_time', 'parallel_time', 'speedup', ...
        'M_l2', 'M_inv_l2', 'm4P_l2', 'B_l2', 'Q4_l2', ...
        'serial_failure_count', 'parallel_failure_count', ...
        'default_parfor_enabled', 'pressure_diagnostic_only', ...
        'production_validated'});
end

function write_step_cache_md(path, s)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 49 Step-Local Cache Summary\n\n');
    fprintf(fid, 'The cache stores step-local qbar, closure blocks, qbar derivatives, and old-state derivatives.\n\n');
    write_fields(fid, s, {'step_cache_valid', ...
        'step_cache_reused_same_dependency', ...
        'step_cache_dependency_hash_exists', 'step_cache_scope', ...
        'step_cache_invalidation_rule', 'has_qbar', 'has_closure_m4P', ...
        'has_closure_B', 'has_closure_Q4', 'has_qbar_derivatives', ...
        'has_old_state_derivatives', 'pressure_diagnostic_only', ...
        'production_validated'});
end

function write_newton_cache_md(path, s)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 49 Newton-Local JVP Cache Summary\n\n');
    fprintf(fid, 'The cache stores coefficient blocks and shape metadata only.\n\n');
    write_fields(fid, s, {'newton_cache_valid', ...
        'newton_dependency_hash_exists', 'newton_cache_scope', ...
        'newton_invalidation_rule', 'newton_invalidated_flag', ...
        'cached_jvp_result_empty', 'cached_krylov_vectors_empty', ...
        'pressure_diagnostic_only', 'production_validated'});
end

function write_pointwise_md(path, audit)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 49 Pointwise Block JVP Equivalence\n\n');
    write_fields(fid, audit, {'success', 'jvp_rel_error', ...
        'jvp_abs_error', 'q_part_error', 'v_part_error', ...
        'split_completeness', 'uses_finite_difference_jvp', ...
        'uses_global_sparse', 'pressure_diagnostic_only', ...
        'production_validated'});
    fprintf(fid, '\n## Terms Moved\n\n');
    write_string_list(fid, audit.terms_moved_to_pointwise_blocks);
    fprintf(fid, '\n## Terms Left In Original Path\n\n');
    write_string_list(fid, audit.terms_left_in_original_path);
end

function copy_or_write_equivalence(path, eq)
    if isfield(eq, 'summary_path') && exist(eq.summary_path, 'file') == 2 && ...
            strcmp(eq.summary_path, path)
        return;
    elseif isfield(eq, 'summary_path') && exist(eq.summary_path, 'file') == 2
        copyfile(eq.summary_path, path);
        return;
    end
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 49 Combined Optimization Equivalence\n\n');
    fprintf(fid, '- `reason`: %s\n', char(eq.reason));
end

function copy_or_write_benchmark(csv_path, md_path, bench)
    if isfield(bench, 'summary_paths')
        if isfield(bench.summary_paths, 'csv') && ...
                exist(bench.summary_paths.csv, 'file') == 2 && ...
                ~strcmp(bench.summary_paths.csv, csv_path)
            copyfile(bench.summary_paths.csv, csv_path);
        end
        if isfield(bench.summary_paths, 'md') && ...
                exist(bench.summary_paths.md, 'file') == 2 && ...
                ~strcmp(bench.summary_paths.md, md_path)
            copyfile(bench.summary_paths.md, md_path);
        end
    end
end

function write_performance_report(path, eq, bench, display, closure_audit, ...
        pointwise_audit, cache_summary)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 49 Performance Report\n\n');
    fprintf(fid, 'The periodic BE2 solver is a medium-grid-bounded, memory-for-time-optimized, closure-parallel-prototyped, pointwise-JVP-audited production-candidate workflow.\n\n');
    fprintf(fid, 'It is not fully production-validated.\n\n');
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n');
    fprintf(fid, '- `preconditioner_deferred`: true\n');
    fprintf(fid, '- `recommended_after_round49`: P0 block diagonal spectral-local right preconditioner\n\n');
    fprintf(fid, '## Equivalence\n\n');
    fprintf(fid, '- `combined_reason`: %s\n', char(eq.reason));
    fprintf(fid, '- `combined_safe_flags_equivalent`: %.16g\n', ...
        double(eq.combined_safe_flags_equivalent));
    fprintf(fid, '- `closure_parfor_reason`: %s\n', char(closure_audit.reason));
    fprintf(fid, '- `pointwise_jvp_rel_error`: %.16g\n', ...
        pointwise_audit.jvp_rel_error);
    fprintf(fid, '- `step_cache_reused_same_dependency`: %.16g\n\n', ...
        double(cache_summary.step_cache_reused_same_dependency));
    fprintf(fid, '## Benchmark\n\n');
    fprintf(fid, '- `benchmark_conclusion`: %s\n', char(bench.conclusion));
    fprintf(fid, '- `efficiency_display`: %s\n\n', char(display.md_path));
    fprintf(fid, '%s\n\n', char(display.note));
    fprintf(fid, '| case | equivalent | runtime_after | speedup | recommendation |\n');
    fprintf(fid, '| --- | --- | ---: | ---: | --- |\n');
    for k = 1:numel(display.rows)
        r = display.rows(k);
        fprintf(fid, '| %s | %.16g | %.16g | %.16g | %s |\n', ...
            char(r.optimization_case), double(r.equivalence_pass), ...
            r.runtime_total_after, r.speedup_vs_baseline, ...
            char(r.recommendation));
    end
end

function write_solver_summary(path, eq, bench, display)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver Round 49 Summary\n\n');
    fprintf(fid, 'periodic BE2 solver is a medium-grid-bounded, memory-for-time-optimized, closure-parallel-prototyped, pointwise-JVP-audited production-candidate workflow.\n\n');
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n');
    fprintf(fid, '- `combined_equivalence_reason`: %s\n', char(eq.reason));
    fprintf(fid, '- `benchmark_conclusion`: %s\n', char(bench.conclusion));
    fprintf(fid, '- `efficiency_display_path`: %s\n', char(display.md_path));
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
        fprintf(fid, '- `%s`\n', char(values(k)));
    end
end

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_round49_performance_report:OpenFailed', ...
            'could not open %s.', path);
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

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
