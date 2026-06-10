function [RQ_forced, terms] = BE2_residual_Q_full_continuous_forced_experiment( ...
    q_new, v_tilde_new, q_cur, ctx, forcing_mid, ops, params, opts)
%BE2_RESIDUAL_Q_FULL_CONTINUOUS_FORCED_EXPERIMENT Full Q forced wrapper.
    if nargin < 7 || isempty(params)
        params = struct();
    end
    if nargin < 8 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_forcing(forcing_mid, ops, 'Q');
    [RQ_unforced, unforced_terms] = BE2_residual_Q_second_order_periodic( ...
        q_new, v_tilde_new, q_cur, ctx, ops, params, opts);
    RQ_forced = RQ_unforced - params.dt .* forcing_mid.f_Q;
    if nargout > 1
        terms = struct();
        terms.experiment_only = true;
        terms.unforced = unforced_terms;
        dt_f_Q = params.dt .* forcing_mid.f_Q;
        terms.forcing_Q_norm = norm(dt_f_Q(:), 2);
        terms.RQ_unforced_norm = norm(RQ_unforced(:), 2);
        terms.RQ_forced_norm = norm(RQ_forced(:), 2);
        terms.projection_count = ctx.proj_info.projection_count;
    end
end

function validate_forcing(forcing_mid, ops, label)
    if ~isstruct(forcing_mid) || ~isfield(forcing_mid, 'f_Q') || ...
            ~isequal(size(forcing_mid.f_Q), [ops.Ny, ops.Nx, 5])
        error('BE2_residual_Q_full_continuous_forced_experiment:InvalidForcing', ...
            '%s forcing is invalid.', label);
    end
end
