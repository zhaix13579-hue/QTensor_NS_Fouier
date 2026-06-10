function op = BE2_make_continuous_forced_jvp_operator_experiment( ...
    U_base, q_cur, q_prev, v_cur, v_prev, p_cur, forcing_mid, ops, params, opts)
%BE2_MAKE_CONTINUOUS_FORCED_JVP_OPERATOR_EXPERIMENT Simplified analytic op.
    if nargin < 9 || isempty(params)
        params = struct();
    end
    if nargin < 10 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);

    [R_base, terms] = BE2_residual_coupled_continuous_forced_experiment( ...
        U_base, q_cur, q_prev, v_cur, v_prev, p_cur, forcing_mid, ...
        ops, params, opts);
    U_base = U_base(:);

    op = struct();
    op.apply = @(dU) continuous_forced_jvp(dU, v_cur, v_prev, ops, params);
    op.size = [numel(U_base), numel(U_base)];
    op.U_base_vec = U_base;
    op.R_base = R_base(:);
    op.R_base_norm = norm(R_base(:), 2);
    op.terms = terms;
    op.forcing_mid = forcing_mid;
    op.q_cur = q_cur;
    op.q_prev = q_prev;
    op.v_cur = v_cur;
    op.v_prev = v_prev;
    op.p_cur = p_cur;
    op.ops = ops;
    op.params = params;
    op.opts = opts;
    op.experiment_only = true;
    op.used_analytic_jvp = true;
end

function JdU = continuous_forced_jvp(dU, v_cur, v_prev, ops, params)
    [dq, dv] = BE2_unpack_unknown_qv(dU, ops);
    dt = params.dt;
    vbar = 1.5 .* v_cur - 0.5 .* v_prev;
    JQ = dq;
    JV = params.rho_s .* dv ...
        + 0.5 .* dt .* params.rho_s .* BE2_advect_vfield_periodic(vbar, dv, ops) ...
        - 0.5 .* dt .* params.eta .* BE2_div_sym_kappa_periodic(dv, ops);
    JdU = BE2_pack_unknown_qv(JQ, JV);
end
