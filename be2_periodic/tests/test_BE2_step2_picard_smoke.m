function diag = test_BE2_step2_picard_smoke()
%TEST_BE2_STEP2_PICARD_SMOKE Tests one experimental Picard smoke step.
    [ops, params, opts, fields] = smoke_case();
    [state_new, step_info] = BE2_step2_picard_smoke( ...
        fields.q_prev, fields.q_cur, fields.v_prev, fields.v_cur, fields.p_cur, ...
        ops, params, opts);

    if any(~isfinite(state_new.q_cur(:))) || any(~isfinite(state_new.v_cur(:))) ...
            || any(~isfinite(state_new.p_cur(:)))
        error('test_BE2_step2_picard_smoke:NonFinite', 'state_new contains NaN/Inf.');
    end
    if ~step_info.q_admissible
        error('test_BE2_step2_picard_smoke:InadmissibleQ', 'q_new is inadmissible.');
    end
    if step_info.div_after_projection >= 1e-6 * max(1, step_info.div_before_projection)
        error('test_BE2_step2_picard_smoke:DivergenceProjectionFailed', ...
            'projection did not sufficiently reduce divergence.');
    end
    if abs(mean(state_new.p_cur(:))) > 1e-10
        error('test_BE2_step2_picard_smoke:PressureMeanFailed', ...
            'p_new mean is not sufficiently close to zero.');
    end
    q_shift_error = norm(state_new.q_prev(:) - fields.q_cur(:), inf);
    v_shift_error = norm(state_new.v_prev(:) - fields.v_cur(:), inf);
    assert_below(q_shift_error, 0, 'q state shift');
    assert_below(v_shift_error, 0, 'v state shift');

    diag = struct();
    diag.initial_residual_norm = step_info.solve_info.initial_residual_norm;
    diag.final_residual_norm = step_info.solve_info.final_residual_norm;
    diag.residual_reduction_ratio = step_info.solve_info.final_residual_norm ...
        / step_info.solve_info.initial_residual_norm;
    diag.div_before_projection = step_info.div_before_projection;
    diag.div_after_projection = step_info.div_after_projection;
    diag.div_reduction_ratio = step_info.div_after_projection ...
        / max(1e-30, step_info.div_before_projection);
    diag.pressure_mean = mean(state_new.p_cur(:));
    diag.q_shift_error = q_shift_error;
    diag.v_shift_error = v_shift_error;
end

function [ops, params, opts, fields] = smoke_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.2, ...
        'eta', 0.8, 'c', 0.7, 'zeta', 1.0, 'I22', 0.9, 'm0', 1.3, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2e-2, ...
        'closure_diagnostics', true, 'picard_max_iter', 8, ...
        'picard_omega_q', 0.05, 'picard_omega_v', 0.05, ...
        'picard_res_tol', 1e-10, 'admissibility_margin', 1e-10));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_step2_picard_smoke:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
