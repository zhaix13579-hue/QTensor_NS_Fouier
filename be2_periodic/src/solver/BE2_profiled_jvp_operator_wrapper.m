function op_profiled = BE2_profiled_jvp_operator_wrapper(op, prof, opts)
%BE2_PROFILED_JVP_OPERATOR_WRAPPER Wrap an analytic JVP apply handle.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    if ~isstruct(op) || ~isfield(op, 'apply') || ~isa(op.apply, ...
            'function_handle')
        error('BE2_profiled_jvp_operator_wrapper:InvalidOperator', ...
            'op.apply must be a function handle.');
    end
    if ~prof.enabled || ~opts.profile_jvp
        op_profiled = op;
        return;
    end

    base_apply = op.apply;
    op_profiled = op;
    op_profiled.unprofiled_apply = base_apply;
    op_profiled.profile_id = prof.profile_id;
    op_profiled.apply = @(dU) profiled_apply(op, base_apply, dU, prof, opts);
end

function y = profiled_apply(op, base_apply, dU, prof, opts)
    if opts.profile_jvp_substages
        sub_op = op;
        sub_op.apply = base_apply;
        [y, sub] = BE2_profile_jvp_apply_substages(sub_op, dU, opts);
        elapsed = sub.core_apply_time;
        record_substage_times(sub, prof);
    else
        t_apply = tic;
        y = base_apply(dU);
        elapsed = toc(t_apply);
    end
    BE2_periodic_profile_accumulator(prof, 'record', ...
        'analytic_jvp_apply', elapsed);
    if opts.profile_gmres
        BE2_periodic_profile_accumulator(prof, 'record', ...
            'gmres_operator_calls', elapsed);
    end
end

function record_substage_times(sub, prof)
    BE2_periodic_profile_accumulator(prof, 'record', ...
        'jvp_unpack_estimate', sub.unpack_time);
    BE2_periodic_profile_accumulator(prof, 'record', ...
        'jvp_core_apply', sub.core_apply_time);
    BE2_periodic_profile_accumulator(prof, 'record', ...
        'jvp_pack_estimate', sub.pack_time);
    BE2_periodic_profile_accumulator(prof, 'record', ...
        'jvp_substage_total', sub.total_time);
end
