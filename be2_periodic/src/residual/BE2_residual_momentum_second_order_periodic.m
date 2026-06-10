function [Rv, terms] = BE2_residual_momentum_second_order_periodic( ...
    v_tilde_new, q_new, p_cur, v_cur, q_cur, ctx, ops, params, opts)
%BE2_RESIDUAL_MOMENTUM_SECOND_ORDER_PERIODIC Momentum residual for periodic BE2.
%   This routine assembles only the momentum equation.  It does not assemble
%   a coupled residual, pressure projection, a time stepper, Newton-GMRES, or
%   JVP solve.
%
%   Interface:
%     [Rv, terms] = BE2_residual_momentum_second_order_periodic( ...
%         v_tilde_new, q_new, p_cur, v_cur, q_cur, ctx, ops, params, opts)
%
%   Shapes:
%     v_tilde_new, v_cur : Ny-by-Nx-by-3
%     q_new, q_cur       : Ny-by-Nx-by-5
%     p_cur              : Ny-by-Nx
%
%   Formula:
%     R_v = left - right, where
%       left =
%         rho_s v_tilde_new
%         + rho_s dt/2 adv(vbar, v_tilde_new)
%         - c dt div(Nbar Iplus)
%         - eta dt div(kappa(v_tilde_new)+kappa(v_tilde_new)^T)
%         - c zeta I22 dt/(2 m0) div(kappa(v_tilde_new)^T M4bar)
%         - dt grad(qbar_raw) · Iplus
%       right =
%         rho_s v_cur
%         - rho_s dt/2 adv(vbar, v_cur)
%         - dt grad(p_cur)
%         - c dt div(Nbar mu_minus_bar)
%         + eta dt div(kappa(v_cur)+kappa(v_cur)^T)
%         + c zeta I22 dt/(2 m0) div(kappa(v_cur)^T M4bar)
%         - dt grad(qbar_raw) · mu_minus_bar.
    if nargin < 8 || isempty(params)
        params = struct();
    end
    if nargin < 9 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(v_tilde_new, q_new, p_cur, v_cur, q_cur, ctx, ops);

    dt = params.dt;
    rho_s = params.rho_s;
    c = params.c;
    eta = params.eta;
    km4_coeff = params.c * params.zeta * params.I22 * params.dt / (2 * params.m0);

    adv_new = BE2_advect_vfield_periodic(ctx.vbar, v_tilde_new, ops);
    adv_cur = BE2_advect_vfield_periodic(ctx.vbar, v_cur, ops);
    gradp = BE2_pressure_gradient_periodic(p_cur, ops);

    visc_new = BE2_div_sym_kappa_periodic(v_tilde_new, ops);
    visc_cur = BE2_div_sym_kappa_periodic(v_cur, ops);

    [Iplus, Iplus_aux] = BE2_Iplus_radau_periodic(q_new, q_cur, ops, params, opts);
    divN_Iplus = BE2_div_N_mu_periodic(ctx.closure, Iplus, ops, params, opts);
    divN_mu_minus = BE2_div_N_mu_periodic(ctx.closure, ctx.mu_minus_bar, ops, params, opts);

    divKM4_new = BE2_div_kappaM4_periodic(v_tilde_new, ctx.closure, ops, params, opts);
    divKM4_cur = BE2_div_kappaM4_periodic(v_cur, ctx.closure, ops, params, opts);

    gradQ_Iplus = BE2_gradQ_dot_mu_periodic(ctx.qbar_raw, Iplus, ops, params, opts);
    gradQ_mu_minus = BE2_gradQ_dot_mu_periodic(ctx.qbar_raw, ctx.mu_minus_bar, ops, params, opts);

    left = rho_s .* v_tilde_new ...
        + 0.5 * rho_s * dt .* adv_new ...
        - c * dt .* divN_Iplus ...
        - eta * dt .* visc_new ...
        - km4_coeff .* divKM4_new ...
        - dt .* gradQ_Iplus;

    right = rho_s .* v_cur ...
        - 0.5 * rho_s * dt .* adv_cur ...
        - dt .* gradp ...
        - c * dt .* divN_mu_minus ...
        + eta * dt .* visc_cur ...
        + km4_coeff .* divKM4_cur ...
        - dt .* gradQ_mu_minus;

    Rv = left - right;

    if nargout > 1
        terms = struct();
        terms.adv_new = adv_new;
        terms.adv_cur = adv_cur;
        terms.gradp = gradp;
        terms.visc_new = visc_new;
        terms.visc_cur = visc_cur;
        terms.Iplus = Iplus;
        terms.Iplus_aux = Iplus_aux;
        terms.mu_minus_bar = ctx.mu_minus_bar;
        terms.divN_Iplus = divN_Iplus;
        terms.divN_mu_minus = divN_mu_minus;
        terms.divKM4_new = divKM4_new;
        terms.divKM4_cur = divKM4_cur;
        terms.gradQ_Iplus = gradQ_Iplus;
        terms.gradQ_mu_minus = gradQ_mu_minus;
        terms.left = left;
        terms.right = right;
        terms.dt = dt;
        terms.rho_s = rho_s;
        terms.c = c;
        terms.eta = eta;
        terms.km4_coeff = km4_coeff;
    end
end

function validate_inputs(v_tilde_new, q_new, p_cur, v_cur, q_cur, ctx, ops)
    if ndims(v_tilde_new) ~= 3 || ~isequal(size(v_tilde_new), [ops.Ny, ops.Nx, 3])
        error('BE2_residual_momentum_second_order_periodic:InvalidVTilde', ...
            'v_tilde_new must be Ny-by-Nx-by-3.');
    end
    if ndims(v_cur) ~= 3 || ~isequal(size(v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_residual_momentum_second_order_periodic:InvalidVCur', ...
            'v_cur must be Ny-by-Nx-by-3.');
    end
    if ndims(q_new) ~= 3 || ~isequal(size(q_new), [ops.Ny, ops.Nx, 5])
        error('BE2_residual_momentum_second_order_periodic:InvalidQNew', ...
            'q_new must be Ny-by-Nx-by-5.');
    end
    if ndims(q_cur) ~= 3 || ~isequal(size(q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_residual_momentum_second_order_periodic:InvalidQCur', ...
            'q_cur must be Ny-by-Nx-by-5.');
    end
    if ~ismatrix(p_cur) || ~isequal(size(p_cur), [ops.Ny, ops.Nx])
        error('BE2_residual_momentum_second_order_periodic:InvalidPressure', ...
            'p_cur must be Ny-by-Nx.');
    end

    required = {'qbar_raw', 'vbar', 'closure', 'mu_minus_bar'};
    for k = 1:numel(required)
        if ~isfield(ctx, required{k})
            error('BE2_residual_momentum_second_order_periodic:InvalidContext', ...
                'ctx.%s is required.', required{k});
        end
    end
    if ndims(ctx.qbar_raw) ~= 3 || ~isequal(size(ctx.qbar_raw), [ops.Ny, ops.Nx, 5])
        error('BE2_residual_momentum_second_order_periodic:InvalidQbarRaw', ...
            'ctx.qbar_raw must be Ny-by-Nx-by-5.');
    end
    if ndims(ctx.vbar) ~= 3 || ~isequal(size(ctx.vbar), [ops.Ny, ops.Nx, 3])
        error('BE2_residual_momentum_second_order_periodic:InvalidVbar', ...
            'ctx.vbar must be Ny-by-Nx-by-3.');
    end
    if ndims(ctx.mu_minus_bar) ~= 3 || ~isequal(size(ctx.mu_minus_bar), [ops.Ny, ops.Nx, 5])
        error('BE2_residual_momentum_second_order_periodic:InvalidMuMinus', ...
            'ctx.mu_minus_bar must be Ny-by-Nx-by-5.');
    end
end
