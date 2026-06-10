function out = BE2_periodic_profile_accumulator(prof, action, varargin)
%BE2_PERIODIC_PROFILE_ACCUMULATOR Persistent passive profile store.
    persistent store
    if isempty(store)
        store = struct();
    end

    if nargin == 1 && ischar(prof) && strcmp(prof, 'clear_all')
        store = struct();
        out = struct();
        return;
    end
    if nargin < 2
        action = 'snapshot';
    end
    if ~isstruct(prof) || ~isfield(prof, 'profile_id')
        out = empty_snapshot(default_stage_names());
        return;
    end

    key = matlab.lang.makeValidName(char(prof.profile_id));
    stages = get_stages(prof);
    if ~isfield(store, key)
        store.(key) = empty_snapshot(stages);
    end

    switch string(action)
        case "reset"
            store.(key) = empty_snapshot(stages);
            out = store.(key);
        case "record"
            if prof.enabled && nargin >= 4
                stage = char(varargin{1});
                elapsed = varargin{2};
                if is_stage(store.(key), stage) && isfinite(elapsed) && ...
                        elapsed >= 0
                    store.(key).time_by_stage.(stage) = ...
                        store.(key).time_by_stage.(stage) + elapsed;
                    store.(key).call_count_by_stage.(stage) = ...
                        store.(key).call_count_by_stage.(stage) + 1;
                    store.(key).max_time_by_stage.(stage) = max( ...
                        store.(key).max_time_by_stage.(stage), elapsed);
                end
            end
            out = finalize_snapshot(store.(key));
        case "metadata"
            if prof.enabled && nargin >= 3
                details = varargin{1};
                store.(key) = add_metadata(store.(key), details);
            end
            out = finalize_snapshot(store.(key));
        case "snapshot"
            out = finalize_snapshot(store.(key));
        case "clear"
            if isfield(store, key)
                store = rmfield(store, key);
            end
            out = empty_snapshot(stages);
        otherwise
            error('BE2_periodic_profile_accumulator:BadAction', ...
                'unknown action %s.', char(action));
    end
end

function snap = empty_snapshot(stages)
    t = struct();
    c = struct();
    m = struct();
    for k = 1:numel(stages)
        t.(stages{k}) = 0;
        c.(stages{k}) = 0;
        m.(stages{k}) = 0;
    end
    snap = struct();
    snap.stage_names = stages;
    snap.time_by_stage = t;
    snap.call_count_by_stage = c;
    snap.max_time_by_stage = m;
    snap.mean_time_by_stage = t;
    snap.gmres_iterations_total = 0;
    snap.gmres_solve_total_time = 0;
    snap.gmres_solve_call_count = 0;
    snap.closure_bfgs_iter_total = 0;
    snap.closure_bfgs_iter_max = 0;
    snap.closure_reset_count = 0;
    snap.closure_line_search_failure_count = 0;
    snap.closure_failure_count = 0;
    snap.notes = strings(0, 1);
end

function snap = finalize_snapshot(snap)
    stages = snap.stage_names;
    for k = 1:numel(stages)
        name = stages{k};
        count = snap.call_count_by_stage.(name);
        if count > 0
            snap.mean_time_by_stage.(name) = ...
                snap.time_by_stage.(name) ./ count;
        else
            snap.mean_time_by_stage.(name) = 0;
        end
    end

    snap.jvp_apply_total_time = snap.time_by_stage.analytic_jvp_apply;
    snap.jvp_apply_call_count = snap.call_count_by_stage.analytic_jvp_apply;
    snap.jvp_apply_mean_time = snap.mean_time_by_stage.analytic_jvp_apply;
    snap.jvp_apply_max_time = snap.max_time_by_stage.analytic_jvp_apply;
    snap.gmres_call_count = snap.call_count_by_stage.gmres_operator_calls;
    snap.gmres_total_time = snap.time_by_stage.gmres_operator_calls;
    snap.residual_eval_total_time = snap.time_by_stage.residual_evaluation;
    snap.residual_eval_call_count = ...
        snap.call_count_by_stage.residual_evaluation;
    snap.residual_eval_mean_time = ...
        snap.mean_time_by_stage.residual_evaluation;
    snap.residual_eval_max_time = ...
        snap.max_time_by_stage.residual_evaluation;
    snap.closure_total_time = snap.time_by_stage.closure_total;
    snap.closure_pointwise_total_time = ...
        snap.time_by_stage.closure_pointwise_bfgs;
    snap.closure_pointwise_call_count = ...
        snap.call_count_by_stage.closure_pointwise_bfgs;
    snap.closure_pointwise_mean_time = ...
        snap.mean_time_by_stage.closure_pointwise_bfgs;
    snap.closure_pointwise_max_time = ...
        snap.max_time_by_stage.closure_pointwise_bfgs;
    snap.closure_block_assembly_time = ...
        snap.time_by_stage.closure_block_assembly;
    snap.projection_total_time = snap.time_by_stage.projection;
    snap.projection_call_count = snap.call_count_by_stage.projection;
    snap.export_total_time = snap.time_by_stage.export;
    snap.export_call_count = snap.call_count_by_stage.export;
    snap.diagnostics_total_time = snap.time_by_stage.diagnostics;
    snap.jvp_unpack_total_time = snap.time_by_stage.jvp_unpack_estimate;
    snap.jvp_unpack_call_count = ...
        snap.call_count_by_stage.jvp_unpack_estimate;
    snap.jvp_core_apply_total_time = snap.time_by_stage.jvp_core_apply;
    snap.jvp_core_apply_call_count = ...
        snap.call_count_by_stage.jvp_core_apply;
    snap.jvp_pack_total_time = snap.time_by_stage.jvp_pack_estimate;
    snap.jvp_pack_call_count = snap.call_count_by_stage.jvp_pack_estimate;
    snap.jvp_substage_total_time = snap.time_by_stage.jvp_substage_total;
    snap.jvp_substage_call_count = ...
        snap.call_count_by_stage.jvp_substage_total;
end

function snap = add_metadata(snap, details)
    if ~isstruct(details)
        return;
    end
    snap.gmres_iterations_total = snap.gmres_iterations_total + ...
        finite_value(details, 'gmres_iterations', 0);
    snap.gmres_solve_total_time = snap.gmres_solve_total_time + ...
        finite_value(details, 'gmres_solve_time', 0);
    if isfield(details, 'gmres_solve_time')
        snap.gmres_solve_call_count = snap.gmres_solve_call_count + 1;
    end
    iter = finite_value(details, 'closure_bfgs_iter', NaN);
    if isfinite(iter)
        snap.closure_bfgs_iter_total = snap.closure_bfgs_iter_total + iter;
        snap.closure_bfgs_iter_max = max(snap.closure_bfgs_iter_max, iter);
    end
    snap.closure_reset_count = snap.closure_reset_count + ...
        finite_value(details, 'closure_reset_count', 0);
    snap.closure_line_search_failure_count = ...
        snap.closure_line_search_failure_count + ...
        finite_value(details, 'closure_line_search_failure_count', 0);
    snap.closure_failure_count = snap.closure_failure_count + ...
        finite_value(details, 'closure_failure_count', 0);
    if isfield(details, 'note') && strlength(string(details.note)) > 0
        snap.notes(end + 1, 1) = string(details.note);
    end
end

function value = finite_value(s, name, default_value)
    if isfield(s, name) && ~isempty(s.(name)) && isfinite(double(s.(name)))
        value = double(s.(name));
    else
        value = default_value;
    end
end

function tf = is_stage(snap, stage)
    tf = isfield(snap.time_by_stage, stage);
end

function stages = get_stages(prof)
    if isfield(prof, 'stage_names') && ~isempty(prof.stage_names)
        stages = prof.stage_names;
    else
        stages = default_stage_names();
    end
end

function names = default_stage_names()
    names = {'analytic_jvp_apply', 'gmres_operator_calls', ...
        'residual_evaluation', 'closure_pointwise_bfgs', ...
        'closure_block_assembly', 'closure_total', 'projection', ...
        'export', 'diagnostics', 'jvp_unpack_estimate', ...
        'jvp_core_apply', 'jvp_pack_estimate', 'jvp_substage_total', ...
        'unknown_inner_solver'};
end
