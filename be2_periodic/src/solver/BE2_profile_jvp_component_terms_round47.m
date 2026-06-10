function varargout = BE2_profile_jvp_component_terms_round47( ...
    op, dU, ~, ops, params, opts)
%BE2_PROFILE_JVP_COMPONENT_TERMS_ROUND47 Passive component timing wrapper.
%   The analytic JVP is still evaluated by op.apply.  This helper does not
%   duplicate or edit JVP mathematical terms.
    if nargin < 4 || isempty(ops)
        if isfield(op, 'ops')
            ops = op.ops;
        else
            ops = struct();
        end
    end
    if nargin < 5 || isempty(params)
        params = struct();
    end
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_operator(op);

    t_total = tic;
    t_unpack = tic;
    unpack_probe(op, dU, ops, opts);
    unpack_time = toc(t_unpack);

    t_const = tic;
    if isstruct(ops) && isfield(ops, 'KX')
        BE2_apply_constant_spectral_cache(ops, params, opts);
    end
    constant_operator_access_time = toc(t_const);

    t_core = tic;
    JdU = op.apply(dU);
    core_time = toc(t_core);

    t_pack = tic;
    JdU = JdU(:);
    pack_time = toc(t_pack);

    jdiag = struct();
    jdiag.unpack_time = unpack_time;
    jdiag.constant_operator_access_time = constant_operator_access_time;
    jdiag.q_component_apply_time = 0;
    jdiag.velocity_component_apply_time = 0;
    jdiag.fft_derivative_time = 0;
    jdiag.closure_dependent_term_time = 0;
    jdiag.core_apply_time = core_time;
    jdiag.pack_time = pack_time;
    jdiag.total_time = toc(t_total);
    jdiag.call_count = 1;
    jdiag.split_completeness = "partial";
    jdiag.notes = ...
        "component timing uses wrapper-level probes; formula internals unchanged";
    jdiag.JdU = JdU;
    jdiag.pressure_diagnostic_only = true;
    jdiag.production_validated = false;

    if nargout <= 1
        varargout{1} = jdiag;
    else
        varargout{1} = JdU;
        varargout{2} = jdiag;
    end
end

function unpack_probe(op, dU, ops, opts)
    if opts.use_shape_only_buffers && isfield(op, 'shape_only_buffer') && ...
            isfield(ops, 'Nx')
        BE2_unpack_unknown_qv_buffered(dU, ops, op.shape_only_buffer, opts);
    elseif isfield(ops, 'Nx')
        BE2_unpack_unknown_qv(dU, ops);
    else
        dU(:);
    end
end

function validate_operator(op)
    if ~isstruct(op) || ~isfield(op, 'apply') || ...
            ~isa(op.apply, 'function_handle')
        error('BE2_profile_jvp_component_terms_round47:InvalidOperator', ...
            'op.apply must be a function handle.');
    end
end
