function diag = test_BE2_step2_full_continuous_forced_manufactured_smoke()
%TEST_BE2_STEP2_FULL_CONTINUOUS_FORCED_MANUFACTURED_SMOKE Round 30 one step.
    [ops, params, opts] = setup_case();
    state0 = BE2_make_full_forced_exact_history(0.0, params.dt, ops, params, opts);
    [state_new, step_info] = BE2_step2_full_continuous_forced_manufactured_smoke( ...
        state0, params.dt, ops, params, opts);
    if ~step_info.step_accepted || ~step_info.used_analytic_jvp || ...
            step_info.final_residual_norm >= step_info.initial_residual_norm
        error('test_BE2_step2_full_continuous_forced_manufactured_smoke:BadStep', ...
            'full forced manufactured step was not accepted.');
    end
    if ~step_info.q_admissible || step_info.q_margin.min_distance_to_lower < 0.25 || ...
            step_info.qbar_projection_count ~= 0
        error('test_BE2_step2_full_continuous_forced_manufactured_smoke:BadQ', ...
            'q diagnostics are invalid.');
    end
    if step_info.div_after_projection > 1.0e-10 || abs(step_info.pressure_mean) > 1.0e-9
        error('test_BE2_step2_full_continuous_forced_manufactured_smoke:BadProjection', ...
            'projection diagnostics are invalid.');
    end
    vals = [step_info.q_error, step_info.v_error, step_info.vtilde_error, ...
        step_info.p_zero_mean_error, step_info.gradp_error];
    if any(~isfinite(vals)) || any(vals < 0)
        error('test_BE2_step2_full_continuous_forced_manufactured_smoke:BadErrors', ...
            'step errors must be finite and nonnegative.');
    end
    if ~isequal(size(state_new.q_cur), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(state_new.v_cur), [ops.Ny, ops.Nx, 3])
        error('test_BE2_step2_full_continuous_forced_manufactured_smoke:BadState', ...
            'state_new shapes are incorrect.');
    end

    diag = struct();
    diag.initial_residual_norm = step_info.initial_residual_norm;
    diag.final_residual_norm = step_info.final_residual_norm;
    diag.residual_reduction_ratio = step_info.residual_reduction_ratio;
    diag.q_l2 = step_info.q_error;
    diag.v_l2 = step_info.v_error;
    diag.vtilde_l2 = step_info.vtilde_error;
    diag.p_zero_mean_l2 = step_info.p_zero_mean_error;
    diag.gradp_l2 = step_info.gradp_error;
    diag.div_after_projection = step_info.div_after_projection;
    diag.q_distance_to_lower = step_info.q_margin.min_distance_to_lower;
    diag.qbar_projection_count = step_info.qbar_projection_count;
    diag.used_analytic_jvp = step_info.used_analytic_jvp;
    diag.forcing_norm = step_info.forcing_norm;
end

function [ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-3, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('manufactured_q_amplitude', 1.0e-3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'gmres_tol', 1.0e-11, 'gmres_maxit', 60, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-13));
end
