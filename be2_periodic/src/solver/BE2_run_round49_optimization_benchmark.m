function bench = BE2_run_round49_optimization_benchmark(opts)
%BE2_RUN_ROUND49_OPTIMIZATION_BENCHMARK Benchmark Round 49 opt-in cases.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    raw = opts;
    raw.Nx = get_value(raw, 'Nx', 16);
    raw.Ny = get_value(raw, 'Ny', raw.Nx);
    raw.num_steps = get_value(raw, 'num_steps', 6);
    raw.T = [];
    raw.initial_case = get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.profile_runtime = get_value(raw, 'profile_runtime', true);
    raw.profile_fine_grained = get_value(raw, 'profile_fine_grained', true);
    raw.profile_jvp_substages = get_value(raw, 'profile_jvp_substages', true);
    raw.save_lightweight = get_value(raw, 'save_lightweight', false);
    raw.save_restart_history = true;
    raw.runtime_cap_seconds = get_value(raw, 'runtime_cap_seconds', 1200);

    base_cases = BE2_round49_optimization_cases();
    single_cases = base_cases(1:end - 1);
    rows = repmat(empty_row(), numel(single_cases), 1);
    final_states = cell(numel(single_cases), 1);
    for k = 1:numel(single_cases)
        [rows(k), final_states{k}] = run_one_case(raw, single_cases(k));
    end
    rows = add_equivalence(rows, final_states, final_states{1}, raw);

    safe_flags = strings(0, 1);
    for k = 2:numel(single_cases)
        if rows(k).equivalence_pass
            safe_flags = [safe_flags; string(single_cases(k).flags(:))]; %#ok<AGROW>
        end
    end
    combined = BE2_round49_optimization_cases(safe_flags);
    [combined_row, combined_state] = run_one_case(raw, combined(end));
    combined_row = add_equivalence(combined_row, {combined_state}, ...
        final_states{1}, raw);
    rows = [rows; combined_row];

    baseline_runtime = max(rows(1).runtime_total, eps);
    for k = 1:numel(rows)
        rows(k).speedup_vs_baseline = baseline_runtime ./ ...
            max(rows(k).runtime_total, eps);
        rows(k).memory_extra_estimate = estimate_memory(rows(k), ...
            raw.Nx, raw.Ny);
    end

    closure_audit = BE2_closure_parfor_equivalence_audit(struct('Nx', ...
        raw.Nx, 'Ny', raw.Ny, 'closure_parallel_backend', "parfor"));
    bench = struct();
    bench.cases = string({rows.name});
    bench.rows = rows;
    bench.success_flags = [rows.success];
    bench.equivalence_flags = [rows.equivalence_pass];
    bench.runtime_total = [rows.runtime_total];
    bench.runtime_per_step = [rows.runtime_per_step];
    bench.closure_time = [rows.closure_time];
    bench.jvp_time = [rows.jvp_time];
    bench.gmres_time = [rows.gmres_time];
    bench.residual_time = [rows.residual_time];
    bench.speedup_vs_baseline = [rows.speedup_vs_baseline];
    bench.memory_extra_estimate = [rows.memory_extra_estimate];
    bench.hotspot_rank = rows(1).hotspot_rank;
    bench.conclusion = choose_conclusion(rows, closure_audit);
    bench.safe_combined_flags = safe_flags;
    bench.closure_backend_reason = string(closure_audit.reason);
    bench.closure_parallel_time_excluding_pool_startup = ...
        closure_audit.parallel_time;
    bench.closure_parallel_time_including_pool_startup = ...
        closure_audit.parallel_time + closure_audit.parpool_startup_time;
    bench.pressure_diagnostic_only = true;
    bench.production_validated = false;
    bench.summary_paths = write_benchmark_reports(bench, raw);
end

function [row, final_state] = run_one_case(raw, case_def)
    opts = BE2_configure_round49_optimization_case(raw, case_def);
    opts.output_basename = char("round49_benchmark_" + string(case_def.name));
    prof = BE2_periodic_profile_context(opts);
    opts.profile_id = prof.profile_id;
    opts.profile_context_initialized = true;
    [result, info] = BE2_run_periodic_case(opts);
    snap = BE2_periodic_profile_accumulator(prof, 'snapshot');

    row = empty_row();
    row.name = string(case_def.name);
    row.enabled_flags = string(case_def.flags);
    row.success = logical(info.success);
    row.reason = string(info.reason);
    row.runtime_total = info.runtime_total;
    row.runtime_per_step = runtime_per_step(info.runtime_total, ...
        info.num_steps_completed);
    row.closure_time = snap.closure_total_time;
    row.jvp_time = snap.jvp_apply_total_time;
    row.gmres_time = snap.gmres_total_time;
    row.residual_time = snap.residual_eval_total_time;
    row.hotspot_rank = rank_hotspots(snap.time_by_stage);
    row.num_steps_completed = info.num_steps_completed;
    final_state = result.final_state;
end

function rows = add_equivalence(rows, states, base, opts)
    tol = get_value(opts, 'equivalence_tol', 1.0e-12);
    for k = 1:numel(rows)
        if rows(k).success && isstruct(states{k}) && isfield(base, 'q_cur')
            rows(k).q_l2 = l2diff(states{k}.q_cur, base.q_cur);
            rows(k).v_l2 = l2diff(states{k}.v_cur, base.v_cur);
            rows(k).combined_qv_l2 = sqrt(rows(k).q_l2.^2 + ...
                rows(k).v_l2.^2);
            rows(k).p_zero_mean_l2 = l2diff(zero_mean(states{k}.p_cur), ...
                zero_mean(base.p_cur));
        end
        rows(k).equivalence_pass = rows(k).success && ...
            rows(k).q_l2 <= tol && rows(k).v_l2 <= tol && ...
            rows(k).combined_qv_l2 <= tol;
    end
end

function bytes = estimate_memory(row, Nx, Ny)
    N = Nx * Ny;
    flags = string(row.enabled_flags);
    bytes = 0;
    if any(flags == "step_local_closure_cache") || ...
            any(flags == "step_local_derivative_cache")
        bytes = bytes + 8 * N * (5 + 5 + 3 + 3 + 25 + 25 + 25);
    end
    if any(flags == "newton_local_jvp_cache") || ...
            any(flags == "pointwise_tensor_block_jvp")
        bytes = bytes + 8 * N * (25 + 15 + 15 + 9);
    end
    if any(flags == "gmres_shape_buffers")
        bytes = bytes + 8 * N * (5 + 3 + 5 + 3 + 8);
    end
end

function conclusion = choose_conclusion(rows, closure_audit)
    legal_unavailable = ["parallel_toolbox_unavailable", ...
        "parallel_pool_unavailable"];
    if any(string(closure_audit.reason) == legal_unavailable)
        conclusion = "parallel_backend_unavailable";
    elseif ~all([rows.equivalence_pass])
        conclusion = "some_optimizations_not_equivalent";
    elseif any(~isfinite([rows.runtime_total]))
        conclusion = "benchmark_inconclusive";
    elseif max([rows.speedup_vs_baseline]) > 1.02
        conclusion = "round49_optimizations_equivalent_and_faster";
    else
        conclusion = "round49_optimizations_equivalent_no_speedup";
    end
end

function paths = write_benchmark_reports(bench, opts)
    export_dir = get_value(opts, 'export_dir', default_export_dir());
    out_dir = fullfile(export_dir, 'round49');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    paths = struct();
    paths.csv = fullfile(out_dir, 'optimization_benchmark.csv');
    paths.md = fullfile(out_dir, 'optimization_benchmark.md');
    write_benchmark_csv(paths.csv, bench);
    write_benchmark_md(paths.md, bench);
end

function write_benchmark_csv(path, bench)
    fields = {'name', 'enabled_flags', 'success', 'equivalence_pass', ...
        'runtime_total', 'runtime_per_step', 'closure_time', 'jvp_time', ...
        'gmres_time', 'residual_time', 'speedup_vs_baseline', ...
        'memory_extra_estimate', 'reason'};
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%s\n', strjoin(fields, ','));
    for k = 1:numel(bench.rows)
        r = bench.rows(k);
        vals = cell(1, numel(fields));
        for j = 1:numel(fields)
            vals{j} = csv_value(get_field(r, fields{j}, []));
        end
        fprintf(fid, '%s\n', strjoin(vals, ','));
    end
end

function write_benchmark_md(path, bench)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 49 Optimization Benchmark\n\n');
    fprintf(fid, '- `conclusion`: %s\n', char(bench.conclusion));
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n\n');
    fprintf(fid, '| case | equivalent | runtime_total | runtime_per_step | closure_time | jvp_time | gmres_time | residual_time | speedup_vs_baseline |\n');
    fprintf(fid, '| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |\n');
    for k = 1:numel(bench.rows)
        r = bench.rows(k);
        fprintf(fid, '| %s | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g |\n', ...
            char(r.name), double(r.equivalence_pass), r.runtime_total, ...
            r.runtime_per_step, r.closure_time, r.jvp_time, ...
            r.gmres_time, r.residual_time, r.speedup_vs_baseline);
    end
end

function row = empty_row()
    row = struct('name', "", 'enabled_flags', strings(0, 1), ...
        'success', false, 'reason', "", 'num_steps_completed', 0, ...
        'runtime_total', NaN, 'runtime_per_step', NaN, ...
        'closure_time', 0, 'jvp_time', 0, 'gmres_time', 0, ...
        'residual_time', 0, 'speedup_vs_baseline', NaN, ...
        'memory_extra_estimate', 0, 'q_l2', NaN, 'v_l2', NaN, ...
        'combined_qv_l2', NaN, 'p_zero_mean_l2', NaN, ...
        'equivalence_pass', false, 'hotspot_rank', strings(0, 1));
end

function rank = rank_hotspots(times)
    allowed = ["analytic_jvp_apply", "gmres_operator_calls", ...
        "residual_evaluation", "closure_pointwise_bfgs", ...
        "closure_block_assembly", "projection", "export", "diagnostics"];
    values = zeros(size(allowed));
    for k = 1:numel(allowed)
        name = char(allowed(k));
        if isfield(times, name)
            values(k) = times.(name);
        end
    end
    [~, order] = sort(values, 'descend');
    rank = allowed(order);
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

function out = csv_value(value)
    if isnumeric(value) || islogical(value)
        if isscalar(value)
            out = sprintf('%.16g', double(value));
        else
            out = ['"' mat2str(value) '"'];
        end
    elseif isstring(value) || ischar(value)
        text = string(value);
        if numel(text) > 1
            text = strjoin(cellstr(text(:).'), '+');
        end
        out = ['"' strrep(char(text), '"', '""') '"'];
    else
        out = '""';
    end
end

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_run_round49_optimization_benchmark:OpenFailed', ...
            'could not open %s.', path);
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
