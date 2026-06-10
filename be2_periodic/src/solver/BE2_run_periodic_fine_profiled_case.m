function profile = BE2_run_periodic_fine_profiled_case(opts)
%BE2_RUN_PERIODIC_FINE_PROFILED_CASE Run passive fine-grained profiling.
    t_wall = tic;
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
    raw.save_lightweight = get_value(raw, 'save_lightweight', true);
    raw.save_restart_history = get_value(raw, 'save_restart_history', true);
    raw.output_stride = get_value(raw, 'output_stride', 2);
    raw.runtime_cap_seconds = get_value(raw, 'runtime_cap_seconds', 600);
    raw.output_basename = get_value(raw, 'output_basename', ...
        'round45_fine_profiled_n16_case');

    prof = BE2_periodic_profile_context(raw);
    raw.profile_id = prof.profile_id;
    raw.profile_context_initialized = true;
    opts = BE2_make_periodic_solver_options(raw);

    try
        [result, run_info] = BE2_run_periodic_case(opts);
    catch err
        result = struct('history', [], 'summary', struct(), ...
            'final_state', struct(), 'saved_states_light', []);
        run_info = failed_run_info(err, t_wall);
    end
    snap = BE2_periodic_profile_accumulator(prof, 'snapshot');
    profile = package_profile(result, run_info, opts, raw, snap, prof);
    if isfield(result, 'output_path')
        profile.output_path = string(result.output_path);
    else
        profile.output_path = "";
    end
    profile.summary_paths = write_fine_profile_exports(profile, opts);
end

function profile = package_profile(result, run_info, opts, raw, snap, prof)
    runtime_total = get_field(run_info, 'runtime_total', NaN);
    completed = get_field(run_info, 'num_steps_completed', 0);
    diag_profile = BE2_periodic_runtime_profile_summary(result, opts);
    profile = struct();
    profile.case_name = string(get_value(raw, 'output_basename', ...
        'round45_fine_profiled_case'));
    profile.success = logical(get_field(run_info, 'success', false));
    profile.reason = string(get_field(run_info, 'reason', 'unknown'));
    if profile.success
        profile.conclusion = "fine_profiled_case_completed";
    else
        profile.conclusion = "fine_profiled_case_incomplete";
    end
    profile.Nx = opts.Nx;
    profile.Ny = opts.Ny;
    profile.num_steps_requested = opts.num_steps;
    profile.num_steps_completed = completed;
    profile.runtime_total = runtime_total;
    profile.runtime_per_step = runtime_per_step(runtime_total, completed);
    profile.time_by_stage = snap.time_by_stage;
    profile.call_count_by_stage = snap.call_count_by_stage;
    profile.mean_time_by_stage = snap.mean_time_by_stage;
    profile.max_time_by_stage = snap.max_time_by_stage;
    profile.fraction_by_stage = stage_fractions(snap.time_by_stage, ...
        runtime_total);
    profile.hotspot_rank = rank_hotspots(snap.time_by_stage);
    profile.max_closure_iter = diag_profile.max_closure_iter;
    profile.max_closure_grad_norm = diag_profile.max_closure_grad_norm;
    profile.mean_newton_iterations = diag_profile.mean_newton_iterations;
    profile.mean_gmres_iterations = diag_profile.mean_gmres_iterations;
    profile.max_gmres_iterations = diag_profile.max_gmres_iterations;
    profile.max_div_after_projection = get_field(run_info, ...
        'max_div_after_projection', NaN);
    profile.min_q_margin = get_field(run_info, 'min_q_margin', NaN);
    profile.closure_failure_count = get_field(run_info, ...
        'closure_failure_count', NaN);
    profile.newton_failure_count = get_field(run_info, ...
        'newton_failure_count', NaN);
    profile.jvp_apply_total_time = snap.jvp_apply_total_time;
    profile.jvp_apply_call_count = snap.jvp_apply_call_count;
    profile.jvp_apply_mean_time = snap.jvp_apply_mean_time;
    profile.jvp_apply_max_time = snap.jvp_apply_max_time;
    profile.gmres_total_time = snap.gmres_total_time;
    profile.gmres_call_count = snap.gmres_call_count;
    profile.gmres_iterations_total = snap.gmres_iterations_total;
    profile.gmres_solve_total_time = snap.gmres_solve_total_time;
    profile.gmres_solve_call_count = snap.gmres_solve_call_count;
    profile.residual_eval_total_time = snap.residual_eval_total_time;
    profile.residual_eval_call_count = snap.residual_eval_call_count;
    profile.residual_eval_mean_time = snap.residual_eval_mean_time;
    profile.residual_eval_max_time = snap.residual_eval_max_time;
    profile.closure_total_time = snap.closure_total_time;
    profile.closure_pointwise_total_time = snap.closure_pointwise_total_time;
    profile.closure_pointwise_call_count = snap.closure_pointwise_call_count;
    profile.closure_pointwise_mean_time = snap.closure_pointwise_mean_time;
    profile.closure_pointwise_max_time = snap.closure_pointwise_max_time;
    profile.closure_block_assembly_time = snap.closure_block_assembly_time;
    profile.closure_bfgs_iter_total = snap.closure_bfgs_iter_total;
    profile.closure_bfgs_iter_max = snap.closure_bfgs_iter_max;
    profile.closure_reset_count = snap.closure_reset_count;
    profile.closure_line_search_failure_count = ...
        snap.closure_line_search_failure_count;
    profile.projection_total_time = snap.projection_total_time;
    profile.projection_call_count = snap.projection_call_count;
    profile.export_total_time = snap.export_total_time;
    profile.export_call_count = snap.export_call_count;
    profile.diagnostics_total_time = snap.diagnostics_total_time;
    profile.profile_runtime = opts.profile_runtime;
    profile.profile_fine_grained = opts.profile_fine_grained;
    profile.profile_id = prof.profile_id;
    profile.pressure_diagnostic_only = true;
    profile.production_validated = false;
    profile.profiling_limitations = ...
        "nested passive timers; stage fractions are diagnostic, not exclusive";
    profile.threshold_check = BE2_check_periodic_solver_diagnostic_thresholds( ...
        result, run_info, opts);
    profile.result = result;
end

function paths = write_fine_profile_exports(profile, opts)
    out_dir = fullfile(opts.export_dir, 'round45');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    paths = struct();
    paths.csv = fullfile(out_dir, 'fine_profile_summary.csv');
    paths.md = fullfile(out_dir, 'fine_profile_summary.md');
    fields = summary_fields();
    write_csv(paths.csv, profile, fields);
    fid = fopen(paths.md, 'w');
    if fid < 0
        error('BE2_run_periodic_fine_profiled_case:OpenFailed', ...
            'could not open %s.', paths.md);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 45 Fine Profile Summary\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, 'Profiling is passive and does not change formulas.\n\n');
    fprintf(fid, 'Limitation: %s.\n\n', char(profile.profiling_limitations));
    write_fields(fid, profile, fields);
    fprintf(fid, '\n## Timing By Stage\n\n');
    write_stage_table(fid, profile);
end

function fields = summary_fields()
    fields = {'case_name', 'Nx', 'Ny', 'num_steps_requested', ...
        'num_steps_completed', 'success', 'reason', 'conclusion', ...
        'runtime_total', 'runtime_per_step', 'max_div_after_projection', ...
        'min_q_margin', 'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_failure_count', 'newton_failure_count', ...
        'mean_newton_iterations', 'mean_gmres_iterations', ...
        'max_gmres_iterations', 'jvp_apply_total_time', ...
        'jvp_apply_call_count', 'gmres_total_time', 'gmres_call_count', ...
        'gmres_iterations_total', 'residual_eval_total_time', ...
        'residual_eval_call_count', 'closure_total_time', ...
        'closure_pointwise_total_time', 'closure_pointwise_call_count', ...
        'closure_block_assembly_time', 'projection_total_time', ...
        'projection_call_count', 'export_total_time', 'export_call_count', ...
        'profile_runtime', 'profile_fine_grained', ...
        'pressure_diagnostic_only', 'production_validated'};
end

function fractions = stage_fractions(times, runtime_total)
    fractions = struct();
    names = fieldnames(times);
    for k = 1:numel(names)
        if isfinite(runtime_total) && runtime_total > 0
            fractions.(names{k}) = times.(names{k}) ./ runtime_total;
        else
            fractions.(names{k}) = NaN;
        end
    end
end

function rank = rank_hotspots(times)
    allowed = ["analytic_jvp_apply", "gmres_operator_calls", ...
        "residual_evaluation", "closure_pointwise_bfgs", ...
        "closure_block_assembly", "projection", "export", ...
        "diagnostics"];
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

function info = failed_run_info(err, t_wall)
    info = struct();
    info.success = false;
    info.reason = ['fine_profile_failure:' err.identifier];
    info.failure_detail = err.message;
    info.num_steps_completed = 0;
    info.max_residual_reduction_ratio = NaN;
    info.max_div_after_projection = NaN;
    info.min_q_margin = NaN;
    info.max_closure_iter = NaN;
    info.max_closure_grad_norm = NaN;
    info.closure_failure_count = NaN;
    info.newton_failure_count = NaN;
    info.runtime_total = toc(t_wall);
end

function value = runtime_per_step(total, steps)
    if isfinite(total) && isfinite(steps) && steps > 0
        value = total ./ steps;
    else
        value = NaN;
    end
end

function write_stage_table(fid, profile)
    fprintf(fid, '| stage | total_time | fraction | call_count | mean_time | max_time |\n');
    fprintf(fid, '| --- | --- | --- | --- | --- | --- |\n');
    names = fieldnames(profile.time_by_stage);
    for k = 1:numel(names)
        name = names{k};
        fprintf(fid, '| %s | %.16g | %.16g | %.16g | %.16g | %.16g |\n', ...
            name, profile.time_by_stage.(name), ...
            profile.fraction_by_stage.(name), ...
            double(profile.call_count_by_stage.(name)), ...
            profile.mean_time_by_stage.(name), ...
            profile.max_time_by_stage.(name));
    end
end

function write_csv(path, s, fields)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_run_periodic_fine_profiled_case:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%s\n', strjoin(fields, ','));
    values = cell(1, numel(fields));
    for k = 1:numel(fields)
        values{k} = csv_value(get_field(s, fields{k}, []));
    end
    fprintf(fid, '%s\n', strjoin(values, ','));
end

function write_fields(fid, s, fields)
    for k = 1:numel(fields)
        fprintf(fid, '- `%s`: %s\n', fields{k}, ...
            value_text(get_field(s, fields{k}, [])));
    end
    fprintf(fid, '- `hotspot_rank`: %s\n', ...
        strjoin(cellstr(string(s.hotspot_rank)), ', '));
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
