function diag = test_BE2_full_be2_forcing_term_diagnostics()
%TEST_BE2_FULL_BE2_FORCING_TERM_DIAGNOSTICS Term norm report checks.
    [ops, params, opts] = setup_case(1.0e-3);
    forcing = BE2_continuous_forcing_full_be2_terms(0.1005, ops, params, opts);
    tdiag = BE2_full_be2_forcing_term_diagnostics(0.1005, forcing, ops, params, opts);
    required = {'Q_t_norm', 'Q_advection_norm', 'M_mu_plus_norm', ...
        'M_mu_minus_norm', 'kappaN_norm', 'f_Q_norm', 'rho_v_t_norm', ...
        'v_advection_norm', 'pressure_grad_norm', 'divN_mu_plus_norm', ...
        'divN_mu_minus_norm', 'viscous_norm', 'divKM4_norm', ...
        'gradQ_mu_plus_norm', 'gradQ_mu_minus_norm', 'f_v_norm'};
    for k = 1:numel(required)
        if ~isfield(tdiag, required{k}) || ~isfinite(tdiag.(required{k}))
            error('test_BE2_full_be2_forcing_term_diagnostics:MissingField', ...
                'missing or nonfinite %s.', required{k});
        end
    end
    if tdiag.projection_count ~= 0 || tdiag.q_min_distance_to_lower < 0.30
        error('test_BE2_full_be2_forcing_term_diagnostics:BadQDiagnostics', ...
            'term diagnostics indicate projection or bad q margin.');
    end

    diag = tdiag;
end

function [ops, params, opts] = setup_case(dt)
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', dt, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 5, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'manufactured_q_amplitude', 1.0e-3));
end

