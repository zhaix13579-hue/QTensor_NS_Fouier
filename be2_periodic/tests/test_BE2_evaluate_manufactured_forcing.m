function diag = test_BE2_evaluate_manufactured_forcing()
%TEST_BE2_EVALUATE_MANUFACTURED_FORCING Exact-state forcing checks.
    [ops, params, opts] = setup_case();
    tn = 1.0e-3;
    dt = params.dt;
    forcing = BE2_evaluate_manufactured_forcing(tn, dt, ops, params, opts);
    if any(~isfinite(forcing.R(:))) || ~isfinite(forcing.R_norm)
        error('test_BE2_evaluate_manufactured_forcing:NonFinite', ...
            'forcing contains NaN/Inf.');
    end
    R_forced = BE2_residual_coupled_forced_experiment( ...
        forcing.U_exact, forcing.q_cur_exact, forcing.q_prev_exact, ...
        forcing.v_cur_exact, forcing.v_prev_exact, forcing.p_cur_exact, ...
        forcing, ops, params, opts);
    forced_norm = norm(R_forced(:), 2);
    if forced_norm > 1.0e-12
        error('test_BE2_evaluate_manufactured_forcing:ExactNotRoot', ...
            'forced residual at exact U should be near zero.');
    end
    if forcing.projection_error.v_l2 > 1.0e-12 || ...
            forcing.projection_error.p_zero_mean_l2 > 1.0e-10
        error('test_BE2_evaluate_manufactured_forcing:ProjectionMismatch', ...
            'manufactured v_tilde projection did not recover exact v/p.');
    end
    if ~forcing.q_margin.is_admissible
        error('test_BE2_evaluate_manufactured_forcing:BadQ', ...
            'exact q_new should be admissible.');
    end

    diag = struct();
    diag.forcing_R_norm = forcing.R_norm;
    diag.forced_exact_norm = forced_norm;
    diag.projection_v_l2 = forcing.projection_error.v_l2;
    diag.projection_p_zero_mean_l2 = forcing.projection_error.p_zero_mean_l2;
    diag.q_distance_to_lower = forcing.q_margin.min_distance_to_lower;
end

function [ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 5.0e-4, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true));
end

