function [Rv_forced, terms] = BE2_residual_momentum_full_continuous_forced_experiment( ...
    v_tilde_new, q_new, p_cur, v_cur, q_cur, ctx, forcing_mid, ops, params, opts)
%BE2_RESIDUAL_MOMENTUM_FULL_CONTINUOUS_FORCED_EXPERIMENT Full V forced wrapper.
    if nargin < 9 || isempty(params)
        params = struct();
    end
    if nargin < 10 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_forcing(forcing_mid, ops);
    [Rv_unforced, unforced_terms] = BE2_residual_momentum_second_order_periodic( ...
        v_tilde_new, q_new, p_cur, v_cur, q_cur, ctx, ops, params, opts);
    Rv_forced = Rv_unforced - params.dt .* forcing_mid.f_v;
    if nargout > 1
        terms = struct();
        terms.experiment_only = true;
        terms.unforced = unforced_terms;
        dt_f_v = params.dt .* forcing_mid.f_v;
        terms.forcing_v_norm = norm(dt_f_v(:), 2);
        terms.Rv_unforced_norm = norm(Rv_unforced(:), 2);
        terms.Rv_forced_norm = norm(Rv_forced(:), 2);
        terms.projection_count = ctx.proj_info.projection_count;
    end
end

function validate_forcing(forcing_mid, ops)
    if ~isstruct(forcing_mid) || ~isfield(forcing_mid, 'f_v') || ...
            ~isequal(size(forcing_mid.f_v), [ops.Ny, ops.Nx, 3])
        error('BE2_residual_momentum_full_continuous_forced_experiment:InvalidForcing', ...
            'momentum forcing is invalid.');
    end
end
