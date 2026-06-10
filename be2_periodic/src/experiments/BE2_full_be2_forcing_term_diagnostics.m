function diag = BE2_full_be2_forcing_term_diagnostics(t_mid, forcing, ops, params, opts)
%BE2_FULL_BE2_FORCING_TERM_DIAGNOSTICS Norms for full continuous forcing.
    if nargin < 4 || isempty(params)
        params = struct(); %#ok<NASGU>
    end
    if nargin < 5 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    if ~isstruct(forcing) || ~isfield(forcing, 'terms')
        error('BE2_full_be2_forcing_term_diagnostics:InvalidForcing', ...
            'forcing must contain terms.');
    end
    terms = forcing.terms;
    diag = struct();
    diag.t_mid = t_mid;
    diag.Q_t_norm = field_norm(terms.Q_t);
    diag.Q_advection_norm = field_norm(terms.Q_advection);
    diag.M_mu_plus_norm = field_norm(terms.M_mu_plus);
    diag.M_mu_minus_norm = field_norm(terms.M_mu_minus);
    diag.kappaN_norm = field_norm(terms.kappaN);
    diag.f_Q_norm = field_norm(forcing.f_Q);

    diag.rho_v_t_norm = field_norm(terms.rho_v_t);
    diag.v_advection_norm = field_norm(terms.v_advection);
    diag.pressure_grad_norm = field_norm(terms.pressure_grad);
    diag.divN_mu_plus_norm = field_norm(terms.divN_mu_plus);
    diag.divN_mu_minus_norm = field_norm(terms.divN_mu_minus);
    diag.viscous_norm = field_norm(terms.viscous);
    diag.divKM4_norm = field_norm(terms.divKM4);
    diag.gradQ_mu_plus_norm = field_norm(terms.gradQ_mu_plus);
    diag.gradQ_mu_minus_norm = field_norm(terms.gradQ_mu_minus);
    diag.f_v_norm = field_norm(forcing.f_v);
    diag.projection_count = forcing.closure.proj_info.projection_count;
    diag.max_projection_correction = forcing.closure.proj_info.max_correction_inf;
    diag.q_min_distance_to_lower = forcing.exact.q_margin.min_distance_to_lower;
    diag.div_v_exact_l2 = forcing.exact.div_v_l2;
    diag.pressure_mean = forcing.exact.pressure_mean;
    diag.ops_size = [ops.Nx, ops.Ny];
end

function value = field_norm(x)
    value = norm(x(:), 2);
end

