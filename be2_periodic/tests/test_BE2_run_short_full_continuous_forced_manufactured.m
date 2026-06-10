function diag = test_BE2_run_short_full_continuous_forced_manufactured()
%TEST_BE2_RUN_SHORT_FULL_CONTINUOUS_FORCED_MANUFACTURED Round 30 short run.
    [ops, params, opts] = setup_case();
    state0 = BE2_make_full_forced_exact_history(0.0, params.dt, ops, params, opts);
    [result, run_info] = BE2_run_short_full_continuous_forced_manufactured( ...
        state0, params.dt, 2.0e-3, ops, params, opts);
    if ~run_info.success || run_info.num_steps ~= 2 || abs(result.t_cur - 2.0e-3) > 1.0e-14
        error('test_BE2_run_short_full_continuous_forced_manufactured:BadRun', ...
            'short full forced manufactured run failed.');
    end
    if run_info.max_div_after_projection > 1.0e-10 || ...
            run_info.min_q_distance_to_lower < 0.25 || ...
            run_info.max_qbar_projection_count ~= 0
        error('test_BE2_run_short_full_continuous_forced_manufactured:BadDiagnostics', ...
            'short run diagnostics are invalid.');
    end
    names = {'q_l2', 'v_l2', 'vtilde_l2', 'p_zero_mean_l2', 'gradp_l2'};
    for k = 1:numel(names)
        val = run_info.final_errors.(names{k});
        if ~isfinite(val) || val < 0
            error('test_BE2_run_short_full_continuous_forced_manufactured:BadError', ...
                '%s must be finite and nonnegative.', names{k});
        end
    end
    if ~isfield(run_info, 'lightweight_history') || ...
            numel(run_info.lightweight_history.t) ~= run_info.num_steps
        error('test_BE2_run_short_full_continuous_forced_manufactured:BadHistory', ...
            'lightweight per-step diagnostics are missing.');
    end

    diag = struct();
    diag.num_steps = run_info.num_steps;
    diag.final_t = result.t_cur;
    diag.q_l2 = run_info.final_errors.q_l2;
    diag.v_l2 = run_info.final_errors.v_l2;
    diag.vtilde_l2 = run_info.final_errors.vtilde_l2;
    diag.max_div_after_projection = run_info.max_div_after_projection;
    diag.min_q_distance_to_lower = run_info.min_q_distance_to_lower;
    diag.max_qbar_projection_count = run_info.max_qbar_projection_count;
    diag.max_residual_reduction_ratio = run_info.max_residual_reduction_ratio;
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
