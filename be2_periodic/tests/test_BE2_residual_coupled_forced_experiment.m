function diag = test_BE2_residual_coupled_forced_experiment()
%TEST_BE2_RESIDUAL_COUPLED_FORCED_EXPERIMENT Wrapper algebra checks.
    [ops, params, opts] = setup_case();
    forcing = BE2_evaluate_manufactured_forcing(1.0e-3, params.dt, ops, params, opts);
    [R_forced, terms] = BE2_residual_coupled_forced_experiment( ...
        forcing.U_exact, forcing.q_cur_exact, forcing.q_prev_exact, ...
        forcing.v_cur_exact, forcing.v_prev_exact, forcing.p_cur_exact, ...
        forcing, ops, params, opts);
    [R_unforced, ~] = BE2_residual_coupled_second_order_periodic( ...
        forcing.U_exact, forcing.q_cur_exact, forcing.q_prev_exact, ...
        forcing.v_cur_exact, forcing.v_prev_exact, forcing.p_cur_exact, ...
        ops, params, opts);
    algebra_inf = norm(R_forced(:) - (R_unforced(:) - forcing.R(:)), inf);
    if algebra_inf > 1.0e-14 || norm(R_forced(:), 2) > 1.0e-12
        error('test_BE2_residual_coupled_forced_experiment:BadAlgebra', ...
            'forced residual wrapper is not R_unforced-forcing.R.');
    end
    if ~isfield(terms, 'experiment_only') || ~terms.experiment_only
        error('test_BE2_residual_coupled_forced_experiment:MissingMarker', ...
            'forced residual terms must mark experiment_only.');
    end

    diag = struct();
    diag.algebra_inf = algebra_inf;
    diag.forced_norm = norm(R_forced(:), 2);
    diag.forcing_norm = terms.forcing_norm;
    diag.unforced_norm = terms.unforced_norm;
end

function [ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 5.0e-4, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true));
end

