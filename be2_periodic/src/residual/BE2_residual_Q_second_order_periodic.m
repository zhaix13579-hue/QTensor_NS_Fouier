function [RQ, terms] = BE2_residual_Q_second_order_periodic(q_new, v_tilde_new, q_cur, ctx, ops, params, opts)
%BE2_RESIDUAL_Q_SECOND_ORDER_PERIODIC Q-equation residual for periodic BE2.
%   This assembles only the Q equation.  It does not assemble momentum
%   residuals, pressure projection, a stepper, Newton-GMRES, or JVPs.
%
%   Formula:
%     R_Q =
%       q_new
%       + dt/2 * [v_tilde_new · grad(qbar)]
%       + dt   * [Mbar * Iplus(q_new,q_cur)]
%       - c*dt/2 * [kappa(v_tilde_new)^T · Nbar]
%       - {
%           q_cur
%           - dt/2 * [v_cur · grad(qbar)]
%           + dt   * [Mbar * mu_minus(qbar)]
%           + c*dt/2 * [kappa(v_cur)^T · Nbar]
%         }.
    if nargin < 6 || isempty(params)
        params = struct();
    end
    if nargin < 7 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(q_new, v_tilde_new, q_cur, ctx, ops);

    dt = params.dt;
    c = params.c;

    adv_new = advect_from_grad(v_tilde_new, ctx.grad_qbar);
    adv_cur = advect_from_grad(ctx.v_cur, ctx.grad_qbar);

    [Iplus, Iplus_aux] = BE2_Iplus_radau_periodic(q_new, q_cur, ops, params, opts);
    if opts.use_round53_pointwise_closure_blocks
        M_Iplus = BE2_apply_pointwise_closure_block_periodic( ...
            ctx.closure.M, Iplus, opts);
        M_mu_minus = BE2_apply_pointwise_closure_block_periodic( ...
            ctx.closure.M, ctx.mu_minus_bar, opts);
        M_apply_mode = "round53_pointwise_closure_block";
    else
        M_Iplus = BE2_apply_block5(ctx.closure.M, Iplus);
        M_mu_minus = BE2_apply_block5(ctx.closure.M, ctx.mu_minus_bar);
        M_apply_mode = "legacy_BE2_apply_block5";
    end

    KN_new = BE2_kappaTN_projection_periodic(v_tilde_new, ctx.closure, ops, params, opts);
    KN_cur = BE2_kappaTN_projection_periodic(ctx.v_cur, ctx.closure, ops, params, opts);

    left = q_new ...
        + 0.5 * dt .* adv_new ...
        + dt .* M_Iplus ...
        - 0.5 * c * dt .* KN_new;

    right = q_cur ...
        - 0.5 * dt .* adv_cur ...
        + dt .* M_mu_minus ...
        + 0.5 * c * dt .* KN_cur;

    RQ = left - right;

    if nargout > 1
        terms = struct();
        terms.adv_new = adv_new;
        terms.adv_cur = adv_cur;
        terms.Iplus = Iplus;
        terms.Iplus_aux = Iplus_aux;
        terms.M_Iplus = M_Iplus;
        terms.M_mu_minus = M_mu_minus;
        terms.M_apply_mode = M_apply_mode;
        terms.KN_new = KN_new;
        terms.KN_cur = KN_cur;
        terms.left = left;
        terms.right = right;
        terms.dt = dt;
        terms.c = c;
    end
end

function adv = advect_from_grad(v, grad_q)
    adv = zeros(size(grad_q.dx));
    for comp = 1:5
        adv(:, :, comp) = v(:, :, 1) .* grad_q.dx(:, :, comp) ...
            + v(:, :, 2) .* grad_q.dy(:, :, comp);
    end
end

function validate_inputs(q_new, v_tilde_new, q_cur, ctx, ops)
    if ndims(q_new) ~= 3 || ~isequal(size(q_new), [ops.Ny, ops.Nx, 5])
        error('BE2_residual_Q_second_order_periodic:InvalidQNew', 'q_new must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(q_cur), size(q_new))
        error('BE2_residual_Q_second_order_periodic:InvalidQCur', 'q_cur must match q_new size.');
    end
    if ndims(v_tilde_new) ~= 3 || ~isequal(size(v_tilde_new), [ops.Ny, ops.Nx, 3])
        error('BE2_residual_Q_second_order_periodic:InvalidVTilde', 'v_tilde_new must be Ny-by-Nx-by-3.');
    end
    required = {'qbar_raw', 'v_cur', 'closure', 'mu_minus_bar', 'grad_qbar'};
    for k = 1:numel(required)
        if ~isfield(ctx, required{k})
            error('BE2_residual_Q_second_order_periodic:InvalidContext', 'ctx.%s is required.', required{k});
        end
    end
    if ~isfield(ctx.grad_qbar, 'dx') || ~isfield(ctx.grad_qbar, 'dy') ...
            || ~isequal(size(ctx.grad_qbar.dx), size(q_new)) ...
            || ~isequal(size(ctx.grad_qbar.dy), size(q_new))
        error('BE2_residual_Q_second_order_periodic:InvalidGradQbar', ...
            'ctx.grad_qbar.dx and dy must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(ctx.v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_residual_Q_second_order_periodic:InvalidContextVCur', 'ctx.v_cur must be Ny-by-Nx-by-3.');
    end
end
