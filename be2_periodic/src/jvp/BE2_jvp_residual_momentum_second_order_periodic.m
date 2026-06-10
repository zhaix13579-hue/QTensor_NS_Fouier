function [JRv, jvp_terms] = BE2_jvp_residual_momentum_second_order_periodic( ...
    v_tilde_new, q_new, dv_tilde_new, dq_new, q_cur, ctx, ops, params, opts)
%BE2_JVP_RESIDUAL_MOMENTUM_SECOND_ORDER_PERIODIC Frozen-context momentum JVP.
%   Only q_new and v_tilde_new are differentiated.
    if nargin < 8 || isempty(params)
        params = struct();
    end
    if nargin < 9 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(v_tilde_new, q_new, dv_tilde_new, dq_new, q_cur, ctx, ops);

    dt = params.dt;
    rho_s = params.rho_s;
    c = params.c;
    eta = params.eta;
    km4_coeff = params.c * params.zeta * params.I22 * params.dt / (2 * params.m0);

    DIplus = BE2_jvp_Iplus_periodic(q_new, q_cur, dq_new, ops, params, opts);
    Jadv = BE2_advect_vfield_periodic(ctx.vbar, dv_tilde_new, ops);
    JdivN = BE2_div_N_mu_periodic(ctx.closure, DIplus, ops, params, opts);
    Jvisc = BE2_div_sym_kappa_periodic(dv_tilde_new, ops);
    JdivKM4 = BE2_div_kappaM4_periodic(dv_tilde_new, ctx.closure, ops, params, opts);
    JgradQ = BE2_gradQ_dot_mu_periodic(ctx.qbar_raw, DIplus, ops, params, opts);

    JRv = rho_s .* dv_tilde_new ...
        + 0.5 * rho_s * dt .* Jadv ...
        - c * dt .* JdivN ...
        - eta * dt .* Jvisc ...
        - km4_coeff .* JdivKM4 ...
        - dt .* JgradQ;

    if nargout > 1
        jvp_terms = struct();
        jvp_terms.DIplus = DIplus;
        jvp_terms.Jadv = Jadv;
        jvp_terms.JdivN = JdivN;
        jvp_terms.Jvisc = Jvisc;
        jvp_terms.JdivKM4 = JdivKM4;
        jvp_terms.JgradQ = JgradQ;
        jvp_terms.dt = dt;
        jvp_terms.rho_s = rho_s;
        jvp_terms.c = c;
        jvp_terms.eta = eta;
        jvp_terms.km4_coeff = km4_coeff;
    end
end

function validate_inputs(v_tilde_new, q_new, dv_tilde_new, dq_new, q_cur, ctx, ops)
    if ndims(v_tilde_new) ~= 3 || ~isequal(size(v_tilde_new), [ops.Ny, ops.Nx, 3])
        error('BE2_jvp_residual_momentum_second_order_periodic:InvalidV', ...
            'v_tilde_new must be Ny-by-Nx-by-3.');
    end
    if ndims(dv_tilde_new) ~= 3 || ~isequal(size(dv_tilde_new), [ops.Ny, ops.Nx, 3])
        error('BE2_jvp_residual_momentum_second_order_periodic:InvalidDV', ...
            'dv_tilde_new must be Ny-by-Nx-by-3.');
    end
    validate_q(q_new, ops, 'q_new');
    validate_q(dq_new, ops, 'dq_new');
    validate_q(q_cur, ops, 'q_cur');
    if ~isstruct(ctx) || ~isfield(ctx, 'closure') || ~isfield(ctx, 'vbar') || ~isfield(ctx, 'qbar_raw')
        error('BE2_jvp_residual_momentum_second_order_periodic:InvalidContext', ...
            'ctx.closure, ctx.vbar, and ctx.qbar_raw are required.');
    end
end

function validate_q(q, ops, name)
    if ndims(q) ~= 3 || ~isequal(size(q), [ops.Ny, ops.Nx, 5])
        error('BE2_jvp_residual_momentum_second_order_periodic:InvalidQ', ...
            '%s must be Ny-by-Nx-by-5.', name);
    end
end
