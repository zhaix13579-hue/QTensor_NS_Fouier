function diag = test_BE2_residual_momentum_full_continuous_forced_experiment()
%TEST_BE2_RESIDUAL_MOMENTUM_FULL_CONTINUOUS_FORCED_EXPERIMENT V wrapper audit.
    [ops, params, opts] = setup_case(1.0e-3);
    data = exact_step_data(0.1, params.dt, ops, params, opts);
    [Rv, terms] = BE2_residual_momentum_full_continuous_forced_experiment( ...
        data.v_tilde_new, data.q_new, data.p_cur, data.v_cur, data.q_cur, ...
        data.ctx, data.forcing_mid, ops, params, opts);
    Rv_norm = norm(Rv(:), 2);
    [v_projected, ~] = BE2_project_velocity_second_order(data.v_tilde_new, ...
        data.p_cur, ops, params);
    projection_error = sqrt(mean((v_projected(:) - data.v_new(:)).^2));
    if ~isfinite(Rv_norm) || Rv_norm <= 1.0e-15
        error('test_BE2_residual_momentum_full_continuous_forced_experiment:BadRv', ...
            'exact-state Rv should be finite and not artificially zero.');
    end
    if projection_error > 1.0e-12 || terms.projection_count ~= 0
        error('test_BE2_residual_momentum_full_continuous_forced_experiment:BadProjection', ...
            'v_tilde pressure relation or qbar projection is invalid.');
    end

    diag = struct();
    diag.Rv_norm = Rv_norm;
    diag.Rv_norm_over_dt = Rv_norm / params.dt;
    diag.Rv_unforced_norm = terms.Rv_unforced_norm;
    diag.forcing_v_norm = terms.forcing_v_norm;
    diag.projection_error = projection_error;
    diag.projection_count = terms.projection_count;
end

function data = exact_step_data(tn, dt, ops, params, opts)
    ex_prev = BE2_manufactured_qv_solution(tn - dt, ops, params, opts);
    ex_cur = BE2_manufactured_qv_solution(tn, ops, params, opts);
    ex_new = BE2_manufactured_qv_solution(tn + dt, ops, params, opts);
    dp = ex_new.p - ex_cur.p;
    [dpx, dpy] = BE2_periodic_gradient(dp, ops);
    v_tilde_new = ex_new.v;
    v_tilde_new(:, :, 1) = v_tilde_new(:, :, 1) + dt / (2 * params.rho_s) * dpx;
    v_tilde_new(:, :, 2) = v_tilde_new(:, :, 2) + dt / (2 * params.rho_s) * dpy;
    ctx = BE2_make_Q_residual_context_periodic(ex_cur.q, ex_prev.q, ...
        ex_cur.v, ex_prev.v, ops, params, opts);
    data = struct('q_new', ex_new.q, 'q_cur', ex_cur.q, ...
        'v_tilde_new', v_tilde_new, 'v_new', ex_new.v, ...
        'p_cur', ex_cur.p, 'v_cur', ex_cur.v, 'ctx', ctx, ...
        'forcing_mid', BE2_continuous_forcing_full_be2_terms(tn + 0.5*dt, ops, params, opts));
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

