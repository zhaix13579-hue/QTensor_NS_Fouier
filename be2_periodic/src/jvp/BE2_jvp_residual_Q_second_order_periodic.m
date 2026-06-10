function [JRQ, jvp_terms] = BE2_jvp_residual_Q_second_order_periodic( ...
    q_new, v_tilde_new, dq_new, dv_tilde_new, q_cur, ctx, ops, params, opts)
%BE2_JVP_RESIDUAL_Q_SECOND_ORDER_PERIODIC Frozen-context Q residual JVP.
%   Only q_new and v_tilde_new are differentiated.  History fields, qbar,
%   vbar, closure, and mu_minus_bar are frozen through ctx.
    if nargin < 8 || isempty(params)
        params = struct();
    end
    if nargin < 9 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(q_new, v_tilde_new, dq_new, dv_tilde_new, q_cur, ctx, ops);

    dt = params.dt;
    c = params.c;

    DIplus = BE2_jvp_Iplus_periodic(q_new, q_cur, dq_new, ops, params, opts);
    if opts.use_round53_pointwise_closure_blocks
        M_DIplus = BE2_apply_pointwise_closure_block_periodic( ...
            ctx.closure.M, DIplus, opts);
        M_DIplus_apply_mode = "round53_pointwise_closure_block_after_DIplus_vector";
    elseif opts.use_round52_pointwise_M_DIplus_jvp
        M_DIplus = BE2_apply_pointwise_M_block_periodic( ...
            ctx.closure.M, DIplus, opts);
        M_DIplus_apply_mode = "round52_pointwise_M_after_DIplus_vector";
    else
        M_DIplus = BE2_apply_block5(ctx.closure.M, DIplus);
        M_DIplus_apply_mode = "legacy_BE2_apply_block5";
    end
    Jadv = BE2_jvp_advect_q_unknown_v_periodic(dv_tilde_new, ctx, ops);
    DKN = BE2_jvp_kappaTN_unknown_v_periodic(dv_tilde_new, ctx, ops, params, opts);

    JRQ = dq_new ...
        + 0.5 * dt .* Jadv ...
        + dt .* M_DIplus ...
        - 0.5 * c * dt .* DKN;

    if nargout > 1
        jvp_terms = struct();
        jvp_terms.DIplus = DIplus;
        jvp_terms.M_DIplus = M_DIplus;
        jvp_terms.M_DIplus_apply_mode = M_DIplus_apply_mode;
        jvp_terms.Jadv = Jadv;
        jvp_terms.DKN = DKN;
        jvp_terms.dt = dt;
        jvp_terms.c = c;
    end
end

function validate_inputs(q_new, v_tilde_new, dq_new, dv_tilde_new, q_cur, ctx, ops)
    validate_q(q_new, ops, 'q_new');
    validate_q(dq_new, ops, 'dq_new');
    validate_q(q_cur, ops, 'q_cur');
    if ndims(v_tilde_new) ~= 3 || ~isequal(size(v_tilde_new), [ops.Ny, ops.Nx, 3])
        error('BE2_jvp_residual_Q_second_order_periodic:InvalidV', ...
            'v_tilde_new must be Ny-by-Nx-by-3.');
    end
    if ndims(dv_tilde_new) ~= 3 || ~isequal(size(dv_tilde_new), [ops.Ny, ops.Nx, 3])
        error('BE2_jvp_residual_Q_second_order_periodic:InvalidDV', ...
            'dv_tilde_new must be Ny-by-Nx-by-3.');
    end
    if ~isstruct(ctx) || ~isfield(ctx, 'closure') || ~isfield(ctx, 'grad_qbar')
        error('BE2_jvp_residual_Q_second_order_periodic:InvalidContext', ...
            'ctx.closure and ctx.grad_qbar are required.');
    end
end

function validate_q(q, ops, name)
    if ndims(q) ~= 3 || ~isequal(size(q), [ops.Ny, ops.Nx, 5])
        error('BE2_jvp_residual_Q_second_order_periodic:InvalidQ', ...
            '%s must be Ny-by-Nx-by-5.', name);
    end
end
