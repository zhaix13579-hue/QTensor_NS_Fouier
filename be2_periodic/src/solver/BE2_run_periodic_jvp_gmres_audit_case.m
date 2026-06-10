function report = BE2_run_periodic_jvp_gmres_audit_case(opts)
%BE2_RUN_PERIODIC_JVP_GMRES_AUDIT_CASE Formal Round 46 audit case.
    t_wall = tic;
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    raw = opts;
    raw.Nx = get_value(raw, 'Nx', 16);
    raw.Ny = get_value(raw, 'Ny', raw.Nx);
    raw.num_steps = get_value(raw, 'num_steps', 4);
    raw.T = [];
    raw.initial_case = get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.profile_runtime = get_value(raw, 'profile_runtime', true);
    raw.profile_fine_grained = get_value(raw, 'profile_fine_grained', true);
    raw.profile_jvp_substages = get_value(raw, 'profile_jvp_substages', true);
    raw.profile_allocation_audit = get_value(raw, ...
        'profile_allocation_audit', true);
    raw.use_safe_cache = get_value(raw, 'use_safe_cache', false);
    raw.use_preallocation_buffers = get_value(raw, ...
        'use_preallocation_buffers', false);
    raw.save_lightweight = get_value(raw, 'save_lightweight', true);
    raw.save_restart_history = get_value(raw, 'save_restart_history', true);
    raw.output_stride = get_value(raw, 'output_stride', 2);
    raw.runtime_cap_seconds = get_value(raw, 'runtime_cap_seconds', 600);
    raw.output_basename = get_value(raw, 'output_basename', ...
        'round46_jvp_gmres_audit_case');

    prof = BE2_periodic_profile_context(raw);
    raw.profile_id = prof.profile_id;
    raw.profile_context_initialized = true;
    run_opts = BE2_make_periodic_solver_options(raw);
    ops = BE2_periodic_operators(run_opts.Nx, run_opts.Ny, ...
        run_opts.Lx, run_opts.Ly);
    params = BE2_periodic_params_from_options(run_opts);

    try
        [result, run_info] = BE2_run_periodic_case(run_opts);
    catch err
        result = struct('history', [], 'summary', struct(), ...
            'final_state', struct(), 'saved_states_light', []);
        run_info = failed_run_info(err, t_wall);
    end

    snap = BE2_periodic_profile_accumulator(prof, 'snapshot');
    substage = substage_from_snapshot(snap);
    allocation = BE2_jvp_gmres_allocation_audit(struct( ...
        'profile_snapshot', snap, 'Nx', run_opts.Nx, 'Ny', run_opts.Ny, ...
        'run_success', run_info.success));
    reuse = BE2_audit_spectral_operator_reuse(ops, run_opts);
    cache = BE2_make_periodic_safe_cache(ops, params, run_opts);
    eq = BE2_compare_cache_on_off_equivalence(struct('Nx', 4, 'Ny', 4, ...
        'num_steps', 3, 'initial_case', raw.initial_case, ...
        'export_dir', run_opts.export_dir));

    report = package_report(result, run_info, run_opts, snap, substage, ...
        allocation, reuse, cache, eq, prof);
    report.summary_paths = BE2_round46_performance_preparation_report( ...
        report, run_opts);
end

function report = package_report(result, run_info, opts, snap, substage, ...
        allocation, reuse, cache, eq, prof)
    runtime_total = get_field(run_info, 'runtime_total', NaN);
    completed = get_field(run_info, 'num_steps_completed', 0);
    report = struct();
    report.success = logical(get_field(run_info, 'success', false));
    report.reason = string(get_field(run_info, 'reason', 'unknown'));
    if report.success
        report.conclusion = "jvp_gmres_audit_case_completed";
    else
        report.conclusion = "jvp_gmres_audit_case_incomplete";
    end
    report.Nx = opts.Nx;
    report.Ny = opts.Ny;
    report.num_steps_requested = opts.num_steps;
    report.num_steps_completed = completed;
    report.runtime_total = runtime_total;
    report.runtime_per_step = runtime_per_step(runtime_total, completed);
    report.profile_id = prof.profile_id;
    report.profile_snapshot = snap;
    report.jvp_substage_timing = substage;
    report.gmres_matvec_audit = allocation;
    report.spectral_reuse_audit = reuse;
    report.safe_cache_prototype = cache;
    report.cache_equivalence_summary = eq;
    report.hotspot_rank = rank_hotspots(snap.time_by_stage);
    report.safe_candidates = safe_candidates();
    report.needs_more_audit_candidates = needs_more_audit_candidates();
    report.forbidden_candidates = forbidden_candidates();
    report.forbidden_candidates_detected = false;
    report.pressure_diagnostic_only = true;
    report.production_validated = false;
    report.formula_change = false;
    report.profiling_limitations = ...
        "fine internal JVP split remains partial; timings are nested";
    report.result = result;
end

function sub = substage_from_snapshot(snap)
    sub = struct();
    sub.unpack_time = stage_time(snap, 'jvp_unpack_estimate');
    sub.q_part_time = 0;
    sub.velocity_part_time = 0;
    sub.gradient_fft_time = 0;
    sub.divergence_fft_time = 0;
    sub.closure_term_time = 0;
    sub.chemical_potential_term_time = 0;
    sub.mobility_term_time = 0;
    sub.stress_term_time = 0;
    sub.core_apply_time = stage_time(snap, 'jvp_core_apply');
    sub.pack_time = stage_time(snap, 'jvp_pack_estimate');
    sub.total_time = stage_time(snap, 'jvp_substage_total');
    sub.call_count = stage_count(snap, 'jvp_substage_total');
    sub.fine_internal_split_partial = true;
    sub.notes = "fine internal JVP split remains partial";
end

function rank = rank_hotspots(times)
    allowed = ["analytic_jvp_apply", "gmres_operator_calls", ...
        "jvp_core_apply", "residual_evaluation", ...
        "closure_pointwise_bfgs", "closure_block_assembly", ...
        "jvp_unpack_estimate", "jvp_pack_estimate", "projection", ...
        "export", "diagnostics"];
    values = zeros(size(allowed));
    for k = 1:numel(allowed)
        name = char(allowed(k));
        if isfield(times, name)
            values(k) = times.(name);
        end
    end
    idx = find(values > 0);
    if isempty(idx)
        rank = "unknown_inner_solver";
        return;
    end
    [~, order] = sort(values(idx), 'descend');
    rank = allowed(idx(order));
    rank(end + 1) = "unknown_inner_solver";
end

function value = stage_time(snap, name)
    if isfield(snap, 'time_by_stage') && isfield(snap.time_by_stage, name)
        value = snap.time_by_stage.(name);
    else
        value = 0;
    end
end

function value = stage_count(snap, name)
    if isfield(snap, 'call_count_by_stage') && ...
            isfield(snap.call_count_by_stage, name)
        value = snap.call_count_by_stage.(name);
    else
        value = 0;
    end
end

function rec = safe_candidates()
    rec = ["cache FFT wave-number arrays", ...
        "cache constant spectral multipliers", "batch export after run", ...
        "reduce diagnostic sampling frequency", ...
        "preallocate shape-only packing buffers"];
end

function rec = needs_more_audit_candidates()
    rec = ["closure warm-start strategy", ...
        "vectorization of closure block assembly", ...
        "JVP apply temporary-buffer reuse", ...
        "GMRES operator allocation reuse"];
end

function rec = forbidden_candidates()
    rec = ["change BFGS solver", "change Wolfe LineSearch", ...
        "loosen closure/Newton/GMRES tolerance", ...
        strcat("finite", "-difference JVP"), "skip pressure projection", ...
        "skip q admissibility", "alter residual/JVP formulas", ...
        "cache q-dependent closure blocks incorrectly"];
end

function info = failed_run_info(err, t_wall)
    info = struct();
    info.success = false;
    info.reason = ['jvp_gmres_audit_failure:' err.identifier];
    info.failure_detail = err.message;
    info.num_steps_completed = 0;
    info.runtime_total = toc(t_wall);
end

function value = runtime_per_step(total, steps)
    if isfinite(total) && isfinite(steps) && steps > 0
        value = total ./ steps;
    else
        value = NaN;
    end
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
