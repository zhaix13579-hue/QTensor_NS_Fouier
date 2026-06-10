function DKN = BE2_jvp_kappaTN_unknown_v_periodic(dv, ctx, ops, params, opts)
%BE2_JVP_KAPPATN_UNKNOWN_V_PERIODIC JVP of kappa(v)^T*Nbar in v.
%   The kappaTN projection is linear in v for frozen closure.
    if nargin < 4 || isempty(params)
        params = struct();
    end
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    validate_context(ctx);
    DKN = BE2_kappaTN_projection_periodic(dv, ctx.closure, ops, params, opts);
end

function validate_context(ctx)
    if ~isstruct(ctx) || ~isfield(ctx, 'closure')
        error('BE2_jvp_kappaTN_unknown_v_periodic:InvalidContext', ...
            'ctx.closure is required.');
    end
end
