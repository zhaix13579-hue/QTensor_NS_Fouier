function bench = BE2_run_periodic_safe_optimization_benchmark(opts)
%BE2_RUN_PERIODIC_SAFE_OPTIMIZATION_BENCHMARK Benchmark default-off prototypes.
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
    raw.profile_jvp_component_terms = get_value(raw, ...
        'profile_jvp_component_terms', true);
    raw.save_lightweight = get_value(raw, 'save_lightweight', true);
    raw.save_restart_history = true;
    raw.output_stride = get_value(raw, 'output_stride', 2);
    raw.runtime_cap_seconds = get_value(raw, 'runtime_cap_seconds', 600);

    cases = make_cases();
    rows = repmat(empty_row(), numel(cases), 1);
    final_states = cell(numel(cases), 1);
    for k = 1:numel(cases)
        case_opts = configure_case(raw, cases(k));
        case_opts.output_basename = char("round47_benchmark_" + cases(k).name);
        [rows(k), final_states{k}] = run_one_case(case_opts, cases(k).name);
    end

    tol = get_value(raw, 'equivalence_tol', 1.0e-12);
    rows = add_equivalence(rows, final_states, tol);
    baseline_runtime = max(rows(1).runtime_total, eps);
    for k = 1:numel(rows)
        rows(k).speedup_vs_baseline = baseline_runtime ./ ...
            max(rows(k).runtime_total, eps);
    end

    bench = struct();
    bench.cases = string({rows.name});
    bench.rows = rows;
    bench.success_flags = [rows.success];
    bench.equivalence_flags = [rows.equivalent_to_baseline];
    bench.runtime_total = [rows.runtime_total];
    bench.runtime_per_step = [rows.runtime_per_step];
    bench.jvp_apply_time = [rows.jvp_apply_time];
    bench.residual_eval_time = [rows.residual_eval_time];
    bench.closure_total_time = [rows.closure_total_time];
    bench.export_time = [rows.export_time];
    bench.speedup_vs_baseline = [rows.speedup_vs_baseline];
    bench.hotspot_rank = rows(1).hotspot_rank;
    bench.conclusion = choose_conclusion(rows);
    bench.pressure_diagnostic_only = true;
    bench.production_validated = false;
end

function cases = make_cases()
    cases = struct('name', {}, 'flags', {});
    cases(end + 1).name = "baseline";
    cases(end).flags = strings(0, 1);
    cases(end + 1).name = "constant_spectral_cache_on";
    cases(end).flags = "constant_spectral_cache";
    cases(end + 1).name = "shape_buffers_on";
    cases(end).flags = "shape_only_buffers";
    cases(end + 1).name = "batch_export_on";
    cases(end).flags = "batch_export";
    cases(end + 1).name = "all_safe_flags_on";
    cases(end).flags = ["constant_spectral_cache", "shape_only_buffers", ...
        "batch_export", "diagnostic_sampling", "jvp_component_terms"];
end

function opts = configure_case(raw, case_def)
    opts = raw;
    opts.use_safe_performance_prototype = false;
    opts.use_constant_spectral_cache = false;
    opts.use_shape_only_buffers = false;
    opts.use_batch_export = false;
    opts.profile_jvp_component_terms = false;
    opts.use_safe_cache = false;
    opts.use_preallocation_buffers = false;
    opts.diagnostic_sampling_stride = 1;
    if ~isempty(case_def.flags)
        opts = BE2_enable_safe_performance_prototype(opts, case_def.flags);
    end
    if any(case_def.flags == "diagnostic_sampling")
        opts.diagnostic_sampling_stride = max(2, ...
            get_value(raw, 'diagnostic_sampling_stride', 2));
    end
end

function [row, final_state] = run_one_case(opts, name)
    prof = BE2_periodic_profile_context(opts);
    opts.profile_id = prof.profile_id;
    opts.profile_context_initialized = true;
    [result, run_info] = BE2_run_periodic_case(opts);
    snap = BE2_periodic_profile_accumulator(prof, 'snapshot');
    row = empty_row();
    row.name = string(name);
    row.success = logical(run_info.success);
    row.reason = string(run_info.reason);
    row.runtime_total = run_info.runtime_total;
    row.runtime_per_step = runtime_per_step(run_info.runtime_total, ...
        run_info.num_steps_completed);
    row.jvp_apply_time = snap.jvp_apply_total_time;
    row.residual_eval_time = snap.residual_eval_total_time;
    row.closure_total_time = snap.closure_total_time;
    row.export_time = snap.export_total_time;
    row.hotspot_rank = rank_hotspots(snap.time_by_stage);
    final_state = result.final_state;
end

function rows = add_equivalence(rows, states, tol)
    base = states{1};
    for k = 1:numel(rows)
        rows(k).q_l2 = l2diff(states{k}.q_cur, base.q_cur);
        rows(k).v_l2 = l2diff(states{k}.v_cur, base.v_cur);
        rows(k).combined_qv_l2 = sqrt(rows(k).q_l2.^2 + rows(k).v_l2.^2);
        rows(k).p_zero_mean_l2 = l2diff(zero_mean(states{k}.p_cur), ...
            zero_mean(base.p_cur));
        rows(k).equivalent_to_baseline = rows(k).success && ...
            rows(k).q_l2 <= tol && rows(k).v_l2 <= tol && ...
            rows(k).combined_qv_l2 <= tol;
    end
end

function conclusion = choose_conclusion(rows)
    if ~all([rows.equivalent_to_baseline])
        conclusion = "safe_prototype_not_equivalent";
    elseif any(~isfinite([rows.runtime_total]))
        conclusion = "safe_prototype_runtime_inconclusive";
    elseif max([rows.speedup_vs_baseline]) > 1.02
        conclusion = "safe_prototype_equivalent_runtime_measured";
    else
        conclusion = "safe_prototype_equivalent_no_speedup";
    end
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

function row = empty_row()
    row = struct('name', "", 'success', false, 'reason', "", ...
        'runtime_total', NaN, 'runtime_per_step', NaN, ...
        'jvp_apply_time', 0, 'residual_eval_time', 0, ...
        'closure_total_time', 0, 'export_time', 0, ...
        'speedup_vs_baseline', NaN, 'equivalent_to_baseline', false, ...
        'q_l2', NaN, 'v_l2', NaN, 'combined_qv_l2', NaN, ...
        'p_zero_mean_l2', NaN, 'hotspot_rank', strings(0, 1));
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

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
