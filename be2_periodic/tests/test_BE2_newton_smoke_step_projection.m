function diag = test_BE2_newton_smoke_step_projection()
%TEST_BE2_NEWTON_SMOKE_STEP_PROJECTION Pressure projection diagnostics.
    [fields, ops, params, opts] = smooth_case();
    [state_new, step_info] = BE2_step2_newton_smoke( ...
        fields.q_prev, fields.q_cur, fields.v_prev, fields.v_cur, ...
        fields.p_cur, ops, params, opts);

    div_tilde = BE2_periodic_divergence(state_new.v_tilde_new, ops);
    div_new = BE2_periodic_divergence(state_new.v_cur, ops);
    div_before = norm(div_tilde(:), 2);
    div_after = norm(div_new(:), 2);
    div_ratio = div_after / max(1, div_before);
    v3_change = norm(reshape(state_new.v_cur(:, :, 3) - state_new.v_tilde_new(:, :, 3), [], 1), 2);
    pressure_mean = mean(state_new.p_cur(:));

    if div_ratio >= 1.0e-6
        error('test_BE2_newton_smoke_step_projection:DivergenceTooLarge', ...
            'projection divergence ratio %.16e too large.', div_ratio);
    end
    assert_below(v3_change, 0, 'v3 projection change');
    if abs(pressure_mean) > 1.0e-10
        error('test_BE2_newton_smoke_step_projection:PressureMean', ...
            'pressure mean %.16e is too large.', pressure_mean);
    end
    assert_below(abs(step_info.div_before_projection - div_before), 1.0e-14, ...
        'div before diagnostic');
    assert_below(abs(step_info.div_after_projection - div_after), 1.0e-14, ...
        'div after diagnostic');

    diag = struct();
    diag.div_before_projection = div_before;
    diag.div_after_projection = div_after;
    diag.div_reduction_ratio = div_ratio;
    diag.v3_change_norm = v3_change;
    diag.pressure_mean = pressure_mean;
    diag.proj_info_v3_change_norm = step_info.proj_info.v3_change_norm;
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

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_newton_smoke_step_projection:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
