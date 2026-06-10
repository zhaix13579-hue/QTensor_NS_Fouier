function diag = test_BE2_short_run_newton_smoke()
%TEST_BE2_SHORT_RUN_NEWTON_SMOKE Very short Newton smoke run.
    [fields, ops, params, opts] = smooth_case();
    q_prev = fields.q_prev;
    q_cur = fields.q_cur;
    v_prev = fields.v_prev;
    v_cur = fields.v_cur;
    p_cur = fields.p_cur;

    steps = 3;
    residual_ratios = zeros(steps, 1);
    div_ratios = zeros(steps, 1);
    pressure_means = zeros(steps, 1);
    q_lower_distances = zeros(steps, 1);
    q_close_flags = false(steps, 1);

    for k = 1:steps
        [state_new, step_info] = BE2_step2_newton_smoke( ...
            q_prev, q_cur, v_prev, v_cur, p_cur, ops, params, opts);
        summary = BE2_step_diagnostics_summary(step_info);
        if ~summary.step_accepted || ~summary.q_admissible
            error('test_BE2_short_run_newton_smoke:BadStep', ...
                'step %d was not accepted/admissible.', k);
        end
        if summary.final_residual_norm >= summary.initial_residual_norm
            error('test_BE2_short_run_newton_smoke:NoResidualDecrease', ...
                'step %d residual did not decrease.', k);
        end
        if summary.div_reduction_ratio >= 1.0e-6
            error('test_BE2_short_run_newton_smoke:BadProjection', ...
                'step %d divergence ratio %.16e too large.', k, summary.div_reduction_ratio);
        end
        if abs(summary.pressure_mean) > 1.0e-10 || any_nonfinite_state(state_new)
            error('test_BE2_short_run_newton_smoke:BadState', ...
                'step %d has bad pressure mean or NaN/Inf.', k);
        end

        residual_ratios(k) = summary.residual_reduction_ratio;
        div_ratios(k) = summary.div_reduction_ratio;
        pressure_means(k) = summary.pressure_mean;
        q_lower_distances(k) = summary.q_min_distance_to_lower;
        q_close_flags(k) = summary.q_close_to_boundary;

        q_prev = state_new.q_prev;
        q_cur = state_new.q_cur;
        v_prev = state_new.v_prev;
        v_cur = state_new.v_cur;
        p_cur = state_new.p_cur;
    end

    diag = struct();
    diag.steps = steps;
    diag.max_residual_reduction_ratio = max(residual_ratios);
    diag.max_div_reduction_ratio = max(div_ratios);
    diag.max_abs_pressure_mean = max(abs(pressure_means));
    diag.min_q_distance_to_lower = min(q_lower_distances);
    diag.any_q_boundary_warning = any(q_close_flags);
    diag.residual_reduction_ratios = residual_ratios;
    diag.div_reduction_ratios = div_ratios;
end

function tf = any_nonfinite_state(s)
    tf = any(~isfinite(s.q_cur(:))) || any(~isfinite(s.v_cur(:))) || ...
        any(~isfinite(s.p_cur(:))) || any(~isfinite(s.v_tilde_new(:)));
end

function [fields, ops, params, opts] = smooth_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'gmres_tol', 1.0e-7, ...
        'gmres_maxit', 30, 'newton_smoke_max_iter', 6));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
end
