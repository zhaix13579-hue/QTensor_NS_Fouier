function op = BE2_make_forced_jvp_operator_experiment( ...
    U_base, q_cur, q_prev, v_cur, v_prev, p_cur, forcing, ops, params, opts)
%BE2_MAKE_FORCED_JVP_OPERATOR_EXPERIMENT Forced residual with analytic JVP.
%   The apply handle calls the existing analytic JVP.  It does not estimate
%   derivatives from residual samples.
    if nargin < 9 || isempty(params)
        params = struct();
    end
    if nargin < 10 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);

    base_op = BE2_make_jvp_operator_periodic( ...
        U_base, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
    [R_base, forced_terms] = BE2_residual_coupled_forced_experiment( ...
        U_base, q_cur, q_prev, v_cur, v_prev, p_cur, forcing, ops, params, opts);

    op = base_op;
    op.apply = @(dU) BE2_jvp_residual_coupled_second_order_periodic( ...
        U_base, dU, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
    op.R_base_unforced = base_op.R_base(:);
    op.R_base = R_base(:);
    op.R_base_norm = norm(R_base(:), 2);
    op.forcing = forcing;
    op.forced_terms = forced_terms;
    op.base_op = base_op;
    op.experiment_only = true;
    op.used_analytic_jvp = true;
end
