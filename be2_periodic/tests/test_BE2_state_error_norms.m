function diag = test_BE2_state_error_norms()
%TEST_BE2_STATE_ERROR_NORMS Same-grid q/v/p error norm checks.
    [ops, params, opts] = smoke_setup();
    ref = BE2_make_convergence_initial_state(ops, params, opts);

    err0 = BE2_compute_state_error_norms(ref, ref, ops, params, opts);
    if err0.combined_l2 ~= 0 || err0.q_linf ~= 0 || err0.v_linf ~= 0 || err0.p_linf ~= 0
        error('test_BE2_state_error_norms:NonzeroSelfError', ...
            'self error should be exactly zero.');
    end

    pert = ref;
    pert.q_cur = pert.q_cur + 0.01;
    pert.v_cur = pert.v_cur - 0.02;
    pert.p_cur = pert.p_cur + 7.0;
    err = BE2_compute_state_error_norms(pert, ref, ops, params, opts);
    assert_close(err.q_l2, 0.01, 1.0e-14, 'q_l2');
    assert_close(err.v_l2, 0.02, 1.0e-14, 'v_l2');
    assert_close(err.p_l2, 0.0, 1.0e-12, 'p_l2 constant offset');
    assert_close(err.q_linf, 0.01, 1.0e-14, 'q_linf');
    assert_close(err.v_linf, 0.02, 1.0e-14, 'v_linf');
    assert_close(err.p_linf, 0.0, 1.0e-12, 'p_linf constant offset');
    assert_close(err.combined_l2, sqrt(0.01^2 + 0.02^2), 1.0e-14, 'combined_l2');

    pert2 = ref;
    pert2.p_cur = pert2.p_cur + 0.03 * sin(ops.X);
    errp = BE2_compute_state_error_norms(pert2, ref, ops, params, opts);
    expected_p = sqrt(mean((0.03 * sin(ops.X(:))).^2));
    assert_close(errp.p_l2, expected_p, 1.0e-14, 'patterned p_l2');
    if any_nonfinite_errors(err) || any_nonfinite_errors(errp)
        error('test_BE2_state_error_norms:NonFinite', 'error norms contain NaN/Inf.');
    end

    diag = struct();
    diag.self_combined_l2 = err0.combined_l2;
    diag.q_l2 = err.q_l2;
    diag.v_l2 = err.v_l2;
    diag.p_constant_offset_l2 = err.p_l2;
    diag.patterned_p_l2 = errp.p_l2;
    diag.combined_l2 = err.combined_l2;
end

function [ops, params, opts] = smoke_setup()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5));
    opts = BE2_default_options(struct('radau_nq', 3));
end

function tf = any_nonfinite_errors(err)
    vals = [err.q_l2, err.v_l2, err.p_l2, err.q_linf, err.v_linf, ...
        err.p_linf, err.combined_l2];
    tf = any(~isfinite(vals)) || any(vals < 0);
end

function assert_close(actual, expected, tol, name)
    if abs(actual - expected) > tol
        error('test_BE2_state_error_norms:Failed', ...
            '%s %.16e != %.16e within %.16e.', name, actual, expected, tol);
    end
end
