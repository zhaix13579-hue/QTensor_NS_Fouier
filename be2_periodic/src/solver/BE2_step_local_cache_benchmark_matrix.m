function bench = BE2_step_local_cache_benchmark_matrix(opts)
%BE2_STEP_LOCAL_CACHE_BENCHMARK_MATRIX Benchmark step-local cache by grid.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    grids = get_value(opts, 'grid_list', [8, 16, 32]);
    repeat_count = get_value(opts, 'repeat_count', 3);
    rows = repmat(empty_row(), numel(grids) * repeat_count, 1);
    idx = 0;
    for g = 1:numel(grids)
        for r = 1:repeat_count
            idx = idx + 1;
            rows(idx) = run_one_repeat(grids(g), r, opts);
        end
    end
    rows = rows(1:idx);
    stats = summarize_stats(rows);

    bench = struct();
    bench.rows = rows;
    bench.grid = [rows.grid];
    bench.repeat_id = [rows.repeat_id];
    bench.runtime_baseline = [rows.runtime_baseline];
    bench.runtime_cache = [rows.runtime_cache];
    bench.runtime_per_step_baseline = [rows.runtime_per_step_baseline];
    bench.runtime_per_step_cache = [rows.runtime_per_step_cache];
    bench.closure_time_baseline = [rows.closure_time_baseline];
    bench.closure_time_cache = [rows.closure_time_cache];
    bench.residual_time_baseline = [rows.residual_time_baseline];
    bench.residual_time_cache = [rows.residual_time_cache];
    bench.jvp_time_baseline = [rows.jvp_time_baseline];
    bench.jvp_time_cache = [rows.jvp_time_cache];
    bench.gmres_time_baseline = [rows.gmres_time_baseline];
    bench.gmres_time_cache = [rows.gmres_time_cache];
    bench.speedup = [rows.speedup];
    bench.equivalence_pass = [rows.equivalence_pass];
    bench.threshold_pass = [rows.threshold_pass];
    bench.stats = stats;
    bench.conclusion = conclusion_from_stats(stats);
    bench.pressure_diagnostic_only = true;
    bench.production_validated = false;
    bench.summary_paths = write_reports(bench, opts);
end

function row = run_one_repeat(n, repeat_id, opts)
    raw = opts;
    raw.Nx = n;
    raw.Ny = n;
    raw.num_steps = get_num_steps(n, opts);
    raw.T = [];
    raw.initial_case = get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.profile_runtime = true;
    raw.profile_fine_grained = true;
    raw.profile_jvp_substages = get_value(raw, 'profile_jvp_substages', false);
    raw.save_lightweight = false;
    raw.save_restart_history = true;

    base_case = struct('name', "baseline", 'flags', strings(0, 1));
    cache_case = struct('name', "step_local_cache_only", ...
        'flags', ["step_local_closure_cache", ...
        "step_local_derivative_cache"]);
    [base, base_state] = run_case(raw, base_case);
    [cache, cache_state] = run_case(raw, cache_case);
    tol = tolerance_for_grid(n, opts);
    q_l2 = l2diff(cache_state.q_cur, base_state.q_cur);
    v_l2 = l2diff(cache_state.v_cur, base_state.v_cur);
    combined_qv_l2 = sqrt(q_l2.^2 + v_l2.^2);
    p_zero_mean_l2 = l2diff(zero_mean(cache_state.p_cur), ...
        zero_mean(base_state.p_cur));
    eq_pass = base.success && cache.success && q_l2 <= tol && ...
        v_l2 <= tol && combined_qv_l2 <= tol;

    row = empty_row();
    row.grid = n;
    row.repeat_id = repeat_id;
    row.num_steps = raw.num_steps;
    row.runtime_baseline = base.runtime_total;
    row.runtime_cache = cache.runtime_total;
    row.runtime_per_step_baseline = base.runtime_per_step;
    row.runtime_per_step_cache = cache.runtime_per_step;
    row.closure_time_baseline = base.closure_time;
    row.closure_time_cache = cache.closure_time;
    row.residual_time_baseline = base.residual_time;
    row.residual_time_cache = cache.residual_time;
    row.jvp_time_baseline = base.jvp_time;
    row.jvp_time_cache = cache.jvp_time;
    row.gmres_time_baseline = base.gmres_time;
    row.gmres_time_cache = cache.gmres_time;
    row.speedup = base.runtime_total ./ max(cache.runtime_total, eps);
    row.q_l2 = q_l2;
    row.v_l2 = v_l2;
    row.combined_qv_l2 = combined_qv_l2;
    row.p_zero_mean_l2 = p_zero_mean_l2;
    row.equivalence_pass = eq_pass;
    row.threshold_pass = eq_pass && row.speedup >= 1.2;
    row.tolerance = tol;
    row.reason = ternary(eq_pass, "equivalent", "difference_exceeded");
end

function [row, final_state] = run_case(raw, case_def)
    opts = BE2_configure_round49_optimization_case(raw, case_def);
    prof = BE2_periodic_profile_context(opts);
    opts.profile_id = prof.profile_id;
    opts.profile_context_initialized = true;
    [result, info] = BE2_run_periodic_case(opts);
    snap = BE2_periodic_profile_accumulator(prof, 'snapshot');
    row = struct();
    row.success = logical(info.success);
    row.reason = string(info.reason);
    row.runtime_total = info.runtime_total;
    row.runtime_per_step = runtime_per_step(info.runtime_total, ...
        info.num_steps_completed);
    row.closure_time = snap.closure_total_time;
    row.residual_time = snap.residual_eval_total_time;
    row.jvp_time = snap.jvp_apply_total_time;
    row.gmres_time = snap.gmres_total_time;
    final_state = result.final_state;
end

function stats = summarize_stats(rows)
    sp = [rows.speedup];
    eq = [rows.equivalence_pass];
    th = [rows.threshold_pass];
    stats = struct();
    stats.speedup_mean = mean(sp(isfinite(sp)));
    stats.speedup_std = std(sp(isfinite(sp)));
    stats.speedup_min = min(sp(isfinite(sp)));
    stats.speedup_max = max(sp(isfinite(sp)));
    stats.equivalence_pass_rate = mean(double(eq));
    stats.threshold_pass_rate = mean(double(th));
end

function conclusion = conclusion_from_stats(stats)
    if stats.equivalence_pass_rate < 1
        conclusion = "do_not_recommend_equivalence_failure";
    elseif stats.speedup_mean >= 1.2
        conclusion = "candidate_for_recommended_opt_in_profile";
    elseif stats.speedup_mean < 1.05
        conclusion = "keep_experimental_no_speedup";
    else
        conclusion = "benchmark_inconclusive";
    end
end

function nsteps = get_num_steps(n, opts)
    if isstruct(opts) && isfield(opts, 'num_steps_by_grid') && ...
            ~isempty(opts.num_steps_by_grid)
        source = opts.num_steps_by_grid;
        if isa(source, 'containers.Map') && isKey(source, n)
            nsteps = source(n);
            return;
        elseif isstruct(source)
            key = sprintf('n%d', n);
            if isfield(source, key)
                nsteps = source.(key);
                return;
            end
        end
    end
    if n <= 8
        nsteps = 8;
    elseif n <= 16
        nsteps = 6;
    else
        nsteps = 4;
    end
    nsteps = get_value(opts, 'num_steps', nsteps);
end

function tol = tolerance_for_grid(n, opts)
    if n >= 16
        tol = get_value(opts, 'large_grid_tolerance', 1.0e-10);
    else
        tol = get_value(opts, 'equivalence_tol', 1.0e-12);
    end
end

function row = empty_row()
    row = struct('grid', NaN, 'repeat_id', NaN, 'num_steps', NaN, ...
        'runtime_baseline', NaN, 'runtime_cache', NaN, ...
        'runtime_per_step_baseline', NaN, 'runtime_per_step_cache', NaN, ...
        'closure_time_baseline', NaN, 'closure_time_cache', NaN, ...
        'residual_time_baseline', NaN, 'residual_time_cache', NaN, ...
        'jvp_time_baseline', NaN, 'jvp_time_cache', NaN, ...
        'gmres_time_baseline', NaN, 'gmres_time_cache', NaN, ...
        'speedup', NaN, 'q_l2', NaN, 'v_l2', NaN, ...
        'combined_qv_l2', NaN, 'p_zero_mean_l2', NaN, ...
        'equivalence_pass', false, 'threshold_pass', false, ...
        'tolerance', NaN, 'reason', "");
end

function paths = write_reports(bench, opts)
    out_dir = fullfile(get_value(opts, 'export_dir', default_export_dir()), ...
        'round50');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    paths = struct();
    paths.csv = fullfile(out_dir, 'step_local_cache_benchmark_matrix.csv');
    paths.md = fullfile(out_dir, 'step_local_cache_benchmark_matrix.md');
    write_csv(paths.csv, bench.rows);
    write_md(paths.md, bench);
end

function write_csv(path, rows)
    fields = {'grid', 'repeat_id', 'num_steps', 'runtime_baseline', ...
        'runtime_cache', 'runtime_per_step_baseline', ...
        'runtime_per_step_cache', 'closure_time_baseline', ...
        'closure_time_cache', 'residual_time_baseline', ...
        'residual_time_cache', 'jvp_time_baseline', 'jvp_time_cache', ...
        'gmres_time_baseline', 'gmres_time_cache', 'speedup', ...
        'q_l2', 'v_l2', 'combined_qv_l2', 'p_zero_mean_l2', ...
        'equivalence_pass', 'threshold_pass', 'reason'};
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%s\n', strjoin(fields, ','));
    for k = 1:numel(rows)
        values = cell(1, numel(fields));
        for j = 1:numel(fields)
            values{j} = csv_value(rows(k).(fields{j}));
        end
        fprintf(fid, '%s\n', strjoin(values, ','));
    end
end

function write_md(path, bench)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 50 step-local cache benchmark matrix\n\n');
    fprintf(fid, '本表为 bounded MATLAB benchmark，不是 production-scale 性能保证。\n\n');
    fprintf(fid, '- `conclusion`: %s\n', char(bench.conclusion));
    fprintf(fid, '- `speedup_mean`: %.16g\n', bench.stats.speedup_mean);
    fprintf(fid, '- `speedup_std`: %.16g\n', bench.stats.speedup_std);
    fprintf(fid, '- `equivalence_pass_rate`: %.16g\n\n', ...
        bench.stats.equivalence_pass_rate);
    fprintf(fid, '| grid | repeat | baseline | cache | speedup | equivalent |\n');
    fprintf(fid, '| ---: | ---: | ---: | ---: | ---: | --- |\n');
    for k = 1:numel(bench.rows)
        r = bench.rows(k);
        fprintf(fid, '| %d | %d | %.16g | %.16g | %.16g | %.16g |\n', ...
            r.grid, r.repeat_id, r.runtime_baseline, r.runtime_cache, ...
            r.speedup, double(r.equivalence_pass));
    end
end

function value = runtime_per_step(total, steps)
    if isfinite(total) && isfinite(steps) && steps > 0
        value = total ./ steps;
    else
        value = NaN;
    end
end

function value = l2diff(a, b)
    d = double(a) - double(b);
    value = sqrt(mean(d(:).^2));
end

function p = zero_mean(p)
    p = p - mean(p(:));
end

function out = ternary(cond, a, b)
    if cond
        out = a;
    else
        out = b;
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

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_step_local_cache_benchmark_matrix:OpenFailed', ...
            'could not open %s.', path);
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
