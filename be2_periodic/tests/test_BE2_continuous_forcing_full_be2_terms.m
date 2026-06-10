function diag = test_BE2_continuous_forcing_full_be2_terms()
%TEST_BE2_CONTINUOUS_FORCING_FULL_BE2_TERMS Full forcing sanity checks.
    [ops, params, opts] = setup_case(1.0e-3);
    forcing = BE2_continuous_forcing_full_be2_terms(0.1005, ops, params, opts);
    if any(~isfinite(forcing.f_Q(:))) || any(~isfinite(forcing.f_v(:)))
        error('test_BE2_continuous_forcing_full_be2_terms:NonFinite', ...
            'full continuous forcing contains NaN/Inf.');
    end
    if ~forcing.q_margin.is_admissible || forcing.q_margin.min_distance_to_lower < 0.30
        error('test_BE2_continuous_forcing_full_be2_terms:BadQMargin', ...
            'manufactured q is not safely admissible.');
    end
    if forcing.projection_count ~= 0
        error('test_BE2_continuous_forcing_full_be2_terms:ProjectionLimiter', ...
            'smooth interior forcing should not trigger qbar projection.');
    end
    if forcing.exact.div_v_l2 > 1.0e-12 || abs(forcing.exact.pressure_mean) > 1.0e-12
        error('test_BE2_continuous_forcing_full_be2_terms:BadExactFields', ...
            'exact v/p diagnostics are invalid.');
    end

    diag = struct();
    diag.f_Q_norm = forcing.term_diagnostics.f_Q_norm;
    diag.f_v_norm = forcing.term_diagnostics.f_v_norm;
    diag.projection_count = forcing.projection_count;
    diag.q_distance_to_lower = forcing.q_margin.min_distance_to_lower;
    diag.div_v_exact_l2 = forcing.exact.div_v_l2;
    diag.pressure_mean = forcing.exact.pressure_mean;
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

