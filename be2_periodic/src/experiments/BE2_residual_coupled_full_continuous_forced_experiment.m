function [R_forced, terms] = BE2_residual_coupled_full_continuous_forced_experiment( ...
    U_vec, q_cur, q_prev, v_cur, v_prev, p_cur, forcing_mid, ops, params, opts)
%BE2_RESIDUAL_COUPLED_FULL_CONTINUOUS_FORCED_EXPERIMENT Full coupled wrapper.
    if nargin < 9 || isempty(params)
        params = struct();
    end
    if nargin < 10 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    [q_new, v_tilde_new] = BE2_unpack_unknown_qv(U_vec, ops);
    ctx = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_cur, v_prev, ...
        ops, params, opts);
    [RQ, termsQ] = BE2_residual_Q_full_continuous_forced_experiment( ...
        q_new, v_tilde_new, q_cur, ctx, forcing_mid, ops, params, opts);
    [Rv, termsV] = BE2_residual_momentum_full_continuous_forced_experiment( ...
        v_tilde_new, q_new, p_cur, v_cur, q_cur, ctx, forcing_mid, ...
        ops, params, opts);
    R_forced = BE2_pack_unknown_qv(RQ, Rv);
    if nargout > 1
        terms = struct();
        terms.experiment_only = true;
        terms.ctx = ctx;
        terms.Q = termsQ;
        terms.V = termsV;
        terms.RQ_norm = norm(RQ(:), 2);
        terms.Rv_norm = norm(Rv(:), 2);
        terms.R_norm = norm(R_forced(:), 2);
        terms.projection_count = ctx.proj_info.projection_count;
    end
end
