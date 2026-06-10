function forcing = BE2_continuous_forcing_full_be2_terms(t, ops, params, opts)
%BE2_CONTINUOUS_FORCING_FULL_BE2_TERMS Full BE2 continuous forcing terms.
    if nargin < 3 || isempty(params)
        params = struct();
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);

    exact = BE2_manufactured_qv_solution(t, ops, params, opts);
    deriv = BE2_manufactured_qv_time_derivatives(t, ops, params, opts);
    closure = BE2_closure_from_qbar_periodic(exact.q, params, opts);
    mu_plus = BE2_mu_plus(exact.q, ops, params, opts);
    mu_minus = BE2_mu_minus(exact.q, ops, params, opts);

    q_adv = advect_q(exact.v, exact.q, ops);
    M_mu_plus = BE2_apply_block5(closure.M, mu_plus);
    M_mu_minus = BE2_apply_block5(closure.M, mu_minus);
    kappaN = BE2_kappaTN_projection_periodic(exact.v, closure, ops, params, opts);

    v_adv = BE2_advect_vfield_periodic(exact.v, exact.v, ops);
    gradp = BE2_pressure_gradient_periodic(exact.p, ops);
    divN_mu_plus = BE2_div_N_mu_periodic(closure, mu_plus, ops, params, opts);
    divN_mu_minus = BE2_div_N_mu_periodic(closure, mu_minus, ops, params, opts);
    visc = BE2_div_sym_kappa_periodic(exact.v, ops);
    divKM4 = BE2_div_kappaM4_periodic(exact.v, closure, ops, params, opts);
    gradQ_mu_plus = BE2_gradQ_dot_mu_periodic(exact.q, mu_plus, ops, params, opts);
    gradQ_mu_minus = BE2_gradQ_dot_mu_periodic(exact.q, mu_minus, ops, params, opts);

    f_Q = deriv.q_t ...
        + q_adv ...
        + M_mu_plus ...
        - M_mu_minus ...
        - params.c .* kappaN;

    f_v = params.rho_s .* deriv.v_t ...
        + params.rho_s .* v_adv ...
        + gradp ...
        - params.c .* divN_mu_plus ...
        + params.c .* divN_mu_minus ...
        - 2 .* params.eta .* visc ...
        - (params.c * params.zeta * params.I22 / params.m0) .* divKM4 ...
        - gradQ_mu_plus ...
        + gradQ_mu_minus;

    forcing = struct();
    forcing.experiment_only = true;
    forcing.model = 'full_be2_continuous_forced';
    forcing.t = t;
    forcing.f_Q = f_Q;
    forcing.f_v = f_v;
    forcing.exact = exact;
    forcing.derivatives = deriv;
    forcing.closure = closure;
    forcing.mu_plus = mu_plus;
    forcing.mu_minus = mu_minus;
    forcing.terms = struct();
    forcing.terms.Q_t = deriv.q_t;
    forcing.terms.Q_advection = q_adv;
    forcing.terms.M_mu_plus = M_mu_plus;
    forcing.terms.M_mu_minus = M_mu_minus;
    forcing.terms.kappaN = kappaN;
    forcing.terms.rho_v_t = params.rho_s .* deriv.v_t;
    forcing.terms.v_advection = params.rho_s .* v_adv;
    forcing.terms.pressure_grad = gradp;
    forcing.terms.divN_mu_plus = params.c .* divN_mu_plus;
    forcing.terms.divN_mu_minus = params.c .* divN_mu_minus;
    forcing.terms.viscous = 2 .* params.eta .* visc;
    forcing.terms.divKM4 = (params.c * params.zeta * params.I22 / params.m0) .* divKM4;
    forcing.terms.gradQ_mu_plus = gradQ_mu_plus;
    forcing.terms.gradQ_mu_minus = gradQ_mu_minus;
    forcing.term_diagnostics = BE2_full_be2_forcing_term_diagnostics( ...
        t, forcing, ops, params, opts);
    forcing.sign_convention = struct();
    forcing.sign_convention.Q = ...
        'f_Q = Q_t + adv + M_mu_plus - M_mu_minus - c*kappaTN';
    forcing.sign_convention.V = ['f_v = rho_v_t + rho_adv + gradp ', ...
        '- c*divN_mu_plus + c*divN_mu_minus - 2*eta*visc ', ...
        '- c*zeta*I22/m0*divKM4 - gradQ_mu_plus + gradQ_mu_minus'];
    forcing.q_margin = exact.q_margin;
    forcing.projection_count = closure.proj_info.projection_count;
    forcing.max_projection_correction = closure.proj_info.max_correction_inf;
end

function adv = advect_q(v, q, ops)
    [qx, qy] = BE2_periodic_derivatives(q, ops);
    adv = zeros(ops.Ny, ops.Nx, 5);
    for comp = 1:5
        adv(:, :, comp) = v(:, :, 1) .* qx(:, :, comp) + ...
            v(:, :, 2) .* qy(:, :, comp);
    end
end

