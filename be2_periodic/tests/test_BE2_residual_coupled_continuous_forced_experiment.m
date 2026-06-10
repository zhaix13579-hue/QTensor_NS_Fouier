function diag = test_BE2_residual_coupled_continuous_forced_experiment()
%TEST_BE2_RESIDUAL_COUPLED_CONTINUOUS_FORCED_EXPERIMENT Residual algebra.
    [ops, params, opts] = setup_case();
    state = exact_initial_state(params.dt, ops, params, opts);
    forcing_mid = BE2_continuous_forcing_simplified_model(0.5 * params.dt, ops, params, opts);
    U0 = BE2_initial_guess_second_order(state.q_cur, state.q_prev, ...
        state.v_cur, state.v_prev, ops, params, opts);
    [R, terms] = BE2_residual_coupled_continuous_forced_experiment( ...
        U0, state.q_cur, state.q_prev, state.v_cur, state.v_prev, ...
        state.p_cur, forcing_mid, ops, params, opts);
    if any(~isfinite(R(:))) || ~terms.experiment_only || terms.R_norm <= 0
        error('test_BE2_residual_coupled_continuous_forced_experiment:BadResidual', ...
            'continuous forced residual diagnostics are invalid.');
    end
    if terms.forcing_v_norm <= 0 || terms.forcing_Q_norm <= 0
        error('test_BE2_residual_coupled_continuous_forced_experiment:MissingForcing', ...
            'forcing contribution norms must be nonzero.');
    end

    diag = struct();
    diag.R_norm = terms.R_norm;
    diag.RQ_norm = terms.RQ_norm;
    diag.Rv_norm = terms.Rv_norm;
    diag.forcing_Q_norm = terms.forcing_Q_norm;
    diag.forcing_v_norm = terms.forcing_v_norm;
end

function state = exact_initial_state(dt, ops, params, opts)
    ex_prev = BE2_manufactured_qv_solution(-dt, ops, params, opts);
    ex_cur = BE2_manufactured_qv_solution(0, ops, params, opts);
    state = struct('q_prev', ex_prev.q, 'q_cur', ex_cur.q, ...
        'v_prev', ex_prev.v, 'v_cur', ex_cur.v, 'p_cur', ex_cur.p);
end

function [ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-3, 'rho_s', 1.1, 'eta', 0.6));
    opts = BE2_default_options(struct('continuous_forced_model', 'velocity_pressure_only'));
end

