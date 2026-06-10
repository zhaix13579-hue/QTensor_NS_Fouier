function diag = test_BE2_residual_coupled_full_continuous_forced_experiment()
%TEST_BE2_RESIDUAL_COUPLED_FULL_CONTINUOUS_FORCED_EXPERIMENT Coupled wrapper.
    [ops, params, opts] = setup_case(1.0e-3);
    data = exact_step_data(0.1, params.dt, ops, params, opts);
    [R, terms] = BE2_residual_coupled_full_continuous_forced_experiment( ...
        data.U_exact, data.q_cur, data.q_prev, data.v_cur, data.v_prev, ...
        data.p_cur, data.forcing_mid, ops, params, opts);
    if any(~isfinite(R(:))) || terms.R_norm <= 1.0e-15
        error('test_BE2_residual_coupled_full_continuous_forced_experiment:BadR', ...
            'coupled exact-state residual must be finite and not artificial zero.');
    end
    if terms.projection_count ~= 0
        error('test_BE2_residual_coupled_full_continuous_forced_experiment:ProjectionLimiter', ...
            'qbar projection contaminated coupled audit.');
    end
    [RQ, Rv] = BE2_unpack_unknown_qv(R, ops);
    split_error = norm(RQ(:), 2) - terms.RQ_norm + norm(Rv(:), 2) - terms.Rv_norm;
    if abs(split_error) > 1.0e-12
        error('test_BE2_residual_coupled_full_continuous_forced_experiment:BadSplit', ...
            'packed residual split diagnostics are inconsistent.');
    end

    diag = struct();
    diag.R_norm = terms.R_norm;
    diag.RQ_norm = terms.RQ_norm;
    diag.Rv_norm = terms.Rv_norm;
    diag.R_norm_over_dt = terms.R_norm / params.dt;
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
    data = struct();
    data.q_prev = ex_prev.q;
    data.q_cur = ex_cur.q;
    data.v_prev = ex_prev.v;
    data.v_cur = ex_cur.v;
    data.p_cur = ex_cur.p;
    data.U_exact = BE2_pack_unknown_qv(ex_new.q, v_tilde_new);
    data.forcing_mid = BE2_continuous_forcing_full_be2_terms(tn + 0.5*dt, ...
        ops, params, opts);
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

