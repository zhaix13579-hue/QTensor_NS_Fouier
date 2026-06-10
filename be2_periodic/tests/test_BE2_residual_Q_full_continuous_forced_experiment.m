function diag = test_BE2_residual_Q_full_continuous_forced_experiment()
%TEST_BE2_RESIDUAL_Q_FULL_CONTINUOUS_FORCED_EXPERIMENT Q wrapper audit.
    [ops, params, opts] = setup_case(1.0e-3);
    data = exact_step_data(0.1, params.dt, ops, params, opts);
    [RQ, terms] = BE2_residual_Q_full_continuous_forced_experiment( ...
        data.q_new, data.v_tilde_new, data.q_cur, data.ctx, ...
        data.forcing_mid, ops, params, opts);
    RQ_norm = norm(RQ(:), 2);
    if ~isfinite(RQ_norm) || RQ_norm <= 1.0e-15
        error('test_BE2_residual_Q_full_continuous_forced_experiment:BadRQ', ...
            'exact-state RQ should be finite and not artificially zero.');
    end
    if terms.projection_count ~= 0
        error('test_BE2_residual_Q_full_continuous_forced_experiment:ProjectionLimiter', ...
            'qbar projection contaminated Q audit.');
    end

    diag = struct();
    diag.RQ_norm = RQ_norm;
    diag.RQ_norm_over_dt = RQ_norm / params.dt;
    diag.RQ_unforced_norm = terms.RQ_unforced_norm;
    diag.forcing_Q_norm = terms.forcing_Q_norm;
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
        'v_tilde_new', v_tilde_new, 'ctx', ctx, ...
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

