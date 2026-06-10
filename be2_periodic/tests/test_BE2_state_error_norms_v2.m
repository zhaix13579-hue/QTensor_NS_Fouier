function diag = test_BE2_state_error_norms_v2()
%TEST_BE2_STATE_ERROR_NORMS_V2 q/v-primary norm checks.
    [ops, params, opts] = smoke_setup();
    ref = BE2_make_convergence_initial_state(ops, params, opts);
    err0 = BE2_compute_state_error_norms_v2(ref, ref, ops, params, opts);
    if err0.combined_qv_l2 ~= 0 || err0.combined_with_pressure_l2 ~= 0
        error('test_BE2_state_error_norms_v2:NonzeroSelfError', ...
            'self error should be zero.');
    end

    pert = ref;
    pert.q_cur = pert.q_cur + 0.01;
    pert.v_cur = pert.v_cur - 0.02;
    pert.p_cur = pert.p_cur + 1.0e4 * sin(ops.X);
    err = BE2_compute_state_error_norms_v2(pert, ref, ops, params, opts);
    expected_qv = sqrt(0.01^2 + 0.02^2);
    assert_close(err.q_l2, 0.01, 1.0e-14, 'q_l2');
    assert_close(err.v_l2, 0.02, 1.0e-14, 'v_l2');
    assert_close(err.combined_qv_l2, expected_qv, 1.0e-14, 'combined_qv_l2');
    if err.combined_with_pressure_l2 <= err.combined_qv_l2 || ...
            err.p_zero_mean_l2 <= 0 || err.gradp_l2 <= 0
        error('test_BE2_state_error_norms_v2:PressureNotSeparate', ...
            'pressure diagnostics should be separate and nonzero.');
    end
    if any_nonfinite(err)
        error('test_BE2_state_error_norms_v2:NonFinite', 'error norms contain NaN/Inf.');
    end

    diag = struct();
    diag.q_l2 = err.q_l2;
    diag.v_l2 = err.v_l2;
    diag.p_zero_mean_l2 = err.p_zero_mean_l2;
    diag.gradp_l2 = err.gradp_l2;
    diag.combined_qv_l2 = err.combined_qv_l2;
    diag.combined_with_pressure_l2 = err.combined_with_pressure_l2;
    diag.pressure_warning = err.pressure_diagnostics.warning;
end

function [ops, params, opts] = smoke_setup()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5));
    opts = BE2_default_options(struct('radau_nq', 3));
end

function tf = any_nonfinite(err)
    vals = [err.q_l2, err.v_l2, err.p_zero_mean_l2, err.gradp_l2, ...
        err.q_linf, err.v_linf, err.p_zero_mean_linf, err.gradp_linf, ...
        err.combined_qv_l2, err.combined_qv_linf, err.combined_with_pressure_l2];
    tf = any(~isfinite(vals)) || any(vals < 0);
end

function assert_close(actual, expected, tol, name)
    if abs(actual - expected) > tol
        error('test_BE2_state_error_norms_v2:Failed', ...
            '%s %.16e != %.16e within %.16e.', name, actual, expected, tol);
    end
end
