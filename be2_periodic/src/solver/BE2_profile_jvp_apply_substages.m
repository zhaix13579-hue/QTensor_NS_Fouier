function [y, sub] = BE2_profile_jvp_apply_substages(op, dU, opts)
%BE2_PROFILE_JVP_APPLY_SUBSTAGES Passive coarse timing around op.apply.
%   This helper does not decompose or reimplement the analytic JVP formula.
%   It only measures wrapper-side unpack/core/pack costs and reports the
%   finer JVP internals as unresolved for future audit.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    validate_inputs(op, dU);

    t_total = tic;
    t_unpack = tic;
    unpack_component_count = probe_unpack_count(op, dU);
    unpack_time = toc(t_unpack);

    t_core = tic;
    y = op.apply(dU);
    core_apply_time = toc(t_core);

    t_pack = tic;
    y = y(:);
    output_length = numel(y);
    pack_time = toc(t_pack);

    sub = empty_substage();
    sub.unpack_time = unpack_time;
    sub.core_apply_time = core_apply_time;
    sub.pack_time = pack_time;
    sub.total_time = toc(t_total);
    sub.call_count = 1;
    sub.unpack_component_count = unpack_component_count;
    sub.output_length = output_length;
    sub.fine_internal_split_partial = true;
    sub.profile_jvp_substages = logical(opts.profile_jvp_substages);
    sub.notes = "fine internal JVP split remains partial";
end

function sub = empty_substage()
    sub = struct();
    sub.unpack_time = 0;
    sub.q_part_time = 0;
    sub.velocity_part_time = 0;
    sub.gradient_fft_time = 0;
    sub.divergence_fft_time = 0;
    sub.closure_term_time = 0;
    sub.chemical_potential_term_time = 0;
    sub.mobility_term_time = 0;
    sub.stress_term_time = 0;
    sub.pack_time = 0;
    sub.core_apply_time = 0;
    sub.total_time = 0;
    sub.call_count = 0;
    sub.unpack_component_count = 0;
    sub.output_length = 0;
    sub.fine_internal_split_partial = true;
    sub.profile_jvp_substages = false;
    sub.notes = "";
end

function n = probe_unpack_count(op, dU)
    if isfield(op, 'ops') && isstruct(op.ops)
        [q_probe, v_probe] = BE2_unpack_unknown_qv(dU, op.ops);
        n = numel(q_probe) + numel(v_probe);
    else
        probe = dU(:);
        n = numel(probe);
    end
end

function validate_inputs(op, dU)
    if ~isstruct(op) || ~isfield(op, 'apply') || ...
            ~isa(op.apply, 'function_handle')
        error('BE2_profile_jvp_apply_substages:InvalidOperator', ...
            'op.apply must be a function handle.');
    end
    if ~isvector(dU)
        error('BE2_profile_jvp_apply_substages:InvalidDirection', ...
            'dU must be a vector.');
    end
end
