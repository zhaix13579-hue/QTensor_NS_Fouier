function diag = test_BE2_per_step_velocity_history()
%TEST_BE2_PER_STEP_VELOCITY_HISTORY Lightweight per-step diagnostics.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5));
    opts = BE2_default_options(struct('convergence_T', 2.0e-5, ...
        'convergence_max_steps', 4));
    state0 = BE2_make_convergence_initial_state(ops, params, opts);
    [run_output, run_info] = BE2_run_short_newton_smoke_trajectory( ...
        state0, ops, params, opts);
    hist = BE2_per_step_velocity_history(run_output, ops, params, opts);

    n = run_info.num_steps;
    fields = {'step', 't', 'vtilde_norm', 'vprojected_norm', ...
        'projection_correction_norm', 'div_vtilde', 'div_vprojected', ...
        'pressure_mean', 'q_margin', 'residual_reduction_ratio'};
    for k = 1:numel(fields)
        if numel(hist.(fields{k})) ~= n
            error('test_BE2_per_step_velocity_history:BadLength', ...
                'hist.%s has the wrong length.', fields{k});
        end
    end
    vals = [hist.vtilde_norm; hist.vprojected_norm; ...
        hist.projection_correction_norm; hist.div_vtilde; ...
        hist.div_vprojected; hist.q_margin; hist.residual_reduction_ratio];
    if any(~isfinite(vals)) || any(vals < 0)
        error('test_BE2_per_step_velocity_history:BadValues', ...
            'history values must be finite and nonnegative.');
    end
    if any(hist.div_vprojected > 1.0e-6) || ...
            any(hist.div_vprojected > hist.div_vtilde + 1.0e-12)
        error('test_BE2_per_step_velocity_history:BadProjectionDiv', ...
            'projected divergence should be small and below vtilde divergence.');
    end
    if any(hist.q_margin <= 0) || hist.has_heavy_closure_blocks
        error('test_BE2_per_step_velocity_history:BadMarginOrHeavyFields', ...
            'q margin must be positive and history must remain lightweight.');
    end

    diag = struct();
    diag.num_steps = n;
    diag.max_div_vtilde = max(hist.div_vtilde);
    diag.max_div_vprojected = max(hist.div_vprojected);
    diag.min_q_margin = min(hist.q_margin);
    diag.max_projection_correction_norm = max(hist.projection_correction_norm);
    diag.has_heavy_closure_blocks = hist.has_heavy_closure_blocks;
end
