function prof = BE2_periodic_profile_context(opts)
%BE2_PERIODIC_PROFILE_CONTEXT Create or rehydrate passive profiling context.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end

    prof = struct();
    prof.is_be2_profile_context = true;
    prof.enabled = logical(get_value(opts, 'profile_runtime', false)) && ...
        logical(get_value(opts, 'profile_fine_grained', false));
    prof.profile_id = string(get_value(opts, 'profile_id', ""));
    should_reset = false;
    if strlength(prof.profile_id) == 0
        prof.profile_id = next_profile_id();
        should_reset = true;
    elseif ~logical(get_value(opts, 'profile_context_initialized', false))
        should_reset = true;
    end

    prof.profile_jvp = logical(get_value(opts, 'profile_jvp', true));
    prof.profile_gmres = logical(get_value(opts, 'profile_gmres', true));
    prof.profile_residual = logical(get_value(opts, 'profile_residual', true));
    prof.profile_closure = logical(get_value(opts, 'profile_closure', true));
    prof.profile_projection = logical(get_value(opts, ...
        'profile_projection', true));
    prof.profile_export = logical(get_value(opts, 'profile_export', true));
    prof.profile_jvp_substages = logical(get_value(opts, ...
        'profile_jvp_substages', false));
    prof.profile_allocation_audit = logical(get_value(opts, ...
        'profile_allocation_audit', false));
    prof.stage_names = stage_names();
    prof.notes = "passive fine-grained profiling; data is diagnostic only";

    if should_reset
        BE2_periodic_profile_accumulator(prof, 'reset');
    end
    snap = BE2_periodic_profile_accumulator(prof, 'snapshot');
    prof.time_by_stage = snap.time_by_stage;
    prof.call_count_by_stage = snap.call_count_by_stage;
end

function id = next_profile_id()
    persistent counter
    if isempty(counter)
        counter = 0;
    end
    counter = counter + 1;
    id = sprintf("be2_profile_%06d", counter);
end

function names = stage_names()
    names = {'analytic_jvp_apply', 'gmres_operator_calls', ...
        'residual_evaluation', 'closure_pointwise_bfgs', ...
        'closure_block_assembly', 'closure_total', 'projection', ...
        'export', 'diagnostics', 'jvp_unpack_estimate', ...
        'jvp_core_apply', 'jvp_pack_estimate', 'jvp_substage_total', ...
        'unknown_inner_solver'};
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
