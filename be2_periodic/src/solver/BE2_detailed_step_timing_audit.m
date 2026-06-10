function audit = BE2_detailed_step_timing_audit(opts)
%BE2_DETAILED_STEP_TIMING_AUDIT Passive Round 48 timing decomposition.
%   The audit uses existing passive timers and explicitly marks fields that
%   are only coarse, partial, or unavailable. It does not alter the solver.
    t_wall = tic;
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    raw = opts;
    raw.Nx = get_value(raw, 'Nx', 16);
    raw.Ny = get_value(raw, 'Ny', raw.Nx);
    raw.num_steps = get_value(raw, 'num_steps', 2);
    raw.T = [];
    raw.initial_case = get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.profile_runtime = get_value(raw, 'profile_runtime', true);
    raw.profile_fine_grained = get_value(raw, 'profile_fine_grained', true);
    raw.profile_closure = get_value(raw, 'profile_closure', true);
    raw.profile_jvp_substages = get_value(raw, ...
        'profile_jvp_substages', true);
    raw.profile_jvp = get_value(raw, 'profile_jvp', true);
    raw.profile_gmres = get_value(raw, 'profile_gmres', true);
    raw.profile_residual = get_value(raw, 'profile_residual', true);
    raw.profile_projection = get_value(raw, 'profile_projection', true);
    raw.save_lightweight = get_value(raw, 'save_lightweight', false);
    raw.save_restart_history = get_value(raw, 'save_restart_history', true);
    raw.output_basename = get_value(raw, 'output_basename', ...
        'round48_detailed_step_timing');

    prof = BE2_periodic_profile_context(raw);
    raw.profile_id = prof.profile_id;
    raw.profile_context_initialized = true;
    run_opts = BE2_make_periodic_solver_options(raw);

    try
        [result, run_info] = BE2_run_periodic_case(run_opts);
    catch err
        result = struct('history', [], 'summary', struct());
        run_info = failed_run_info(err, t_wall);
    end

    snap = BE2_periodic_profile_accumulator(prof, 'snapshot');
    audit = package_audit(result, run_info, run_opts, snap, prof, t_wall);
end

function audit = package_audit(result, run_info, opts, snap, prof, t_wall)
    completed = get_field(run_info, 'num_steps_completed', 0);
    total_runtime = get_field(run_info, 'runtime_total', toc(t_wall));
    audit = struct();
    audit.Nx = opts.Nx;
    audit.Ny = opts.Ny;
    audit.num_steps = opts.num_steps;
    audit.num_steps_completed = completed;
    audit.success = logical(get_field(run_info, 'success', false));
    audit.reason = string(get_field(run_info, 'reason', 'unknown'));
    audit.total_runtime = total_runtime;
    audit.runtime_per_step = per_step(total_runtime, completed);
    audit.startup_time = NaN;
    audit.closure_total_time = stage_time(snap, 'closure_total');
    audit.closure_pointwise_bfgs_time = stage_time(snap, ...
        'closure_pointwise_bfgs');
    audit.closure_m4tensor_time = stage_time(snap, ...
        'closure_block_assembly');
    audit.closure_block_assembly_time = stage_time(snap, ...
        'closure_block_assembly');
    audit.residual_total_time = stage_time(snap, 'residual_evaluation');
    audit.residual_fft_derivative_time = NaN;
    audit.residual_pointwise_tensor_time = NaN;
    audit.jvp_total_time = stage_time(snap, 'analytic_jvp_apply');
    audit.jvp_fft_derivative_time = NaN;
    audit.jvp_pointwise_tensor_time = NaN;
    audit.jvp_pack_unpack_time = stage_time(snap, 'jvp_unpack_estimate') + ...
        stage_time(snap, 'jvp_pack_estimate');
    audit.gmres_total_time = get_field(snap, 'gmres_solve_total_time', ...
        stage_time(snap, 'gmres_operator_calls'));
    audit.gmres_matvec_count = get_field(snap, 'gmres_call_count', ...
        stage_count(snap, 'gmres_operator_calls'));
    audit.newton_total_time = audit.gmres_total_time + ...
        audit.residual_total_time + audit.jvp_total_time;
    audit.projection_time = stage_time(snap, 'projection');
    audit.diagnostics_time = stage_time(snap, 'diagnostics');
    audit.export_time = stage_time(snap, 'export');
    audit.hotspot_rank = rank_hotspots(snap.time_by_stage);
    audit.field_status = field_status();
    audit.profile_id = prof.profile_id;
    audit.profile_snapshot = snap;
    audit.result_summary = get_field(result, 'summary', struct());
    audit.pressure_diagnostic_only = true;
    audit.production_validated = false;
    audit.notes = "nested passive timing; unavailable fields are not guessed";
end

function status = field_status()
    status = struct();
    measured = {'total_runtime', 'runtime_per_step', 'closure_total_time', ...
        'closure_pointwise_bfgs_time', 'closure_block_assembly_time', ...
        'residual_total_time', 'jvp_total_time', 'gmres_total_time', ...
        'gmres_matvec_count', 'projection_time', 'diagnostics_time', ...
        'export_time'};
    for k = 1:numel(measured)
        status.(measured{k}) = "measured";
    end
    status.startup_time = "unavailable";
    status.closure_m4tensor_time = "partial";
    status.residual_fft_derivative_time = "unavailable";
    status.residual_pointwise_tensor_time = "unavailable";
    status.jvp_fft_derivative_time = "unavailable";
    status.jvp_pointwise_tensor_time = "unavailable";
    status.jvp_pack_unpack_time = "partial";
    status.newton_total_time = "partial";
    status.hotspot_rank = "measured";
end

function rank = rank_hotspots(times)
    allowed = ["analytic_jvp_apply", "gmres_operator_calls", ...
        "residual_evaluation", "closure_pointwise_bfgs", ...
        "closure_block_assembly", "projection", "diagnostics", "export"];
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

function value = per_step(total, steps)
    if isfinite(total) && isfinite(steps) && steps > 0
        value = total ./ steps;
    else
        value = NaN;
    end
end

function info = failed_run_info(err, t_wall)
    info = struct();
    info.success = false;
    info.reason = ['round48_timing_audit_failure:' err.identifier];
    info.failure_detail = err.message;
    info.num_steps_completed = 0;
    info.runtime_total = toc(t_wall);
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
