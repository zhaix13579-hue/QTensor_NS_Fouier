function diag = test_BE2_manufactured_qv_time_derivatives()
%TEST_BE2_MANUFACTURED_QV_TIME_DERIVATIVES Analytic time derivative checks.
    [ops, params, opts] = setup_case();
    t = 0.21;
    h = 1.0e-6;
    deriv = BE2_manufactured_qv_time_derivatives(t, ops, params, opts);
    plus = BE2_manufactured_qv_solution(t + h, ops, params, opts);
    minus = BE2_manufactured_qv_solution(t - h, ops, params, opts);
    q_ref = (plus.q - minus.q) ./ (2 * h);
    v_ref = (plus.v - minus.v) ./ (2 * h);
    p_ref = (plus.p - minus.p) ./ (2 * h);
    q_rel = relerr(deriv.q_t, q_ref);
    v_rel = relerr(deriv.v_t, v_ref);
    p_rel = relerr(deriv.p_t, p_ref);
    exact = BE2_manufactured_qv_solution(t, ops, params, opts);
    if q_rel > 1.0e-8 || v_rel > 1.0e-8 || p_rel > 1.0e-8
        error('test_BE2_manufactured_qv_time_derivatives:BadDerivative', ...
            'analytic time derivatives do not match test perturbation.');
    end
    if ~exact.q_margin.is_admissible || exact.div_v_l2 > 1.0e-12
        error('test_BE2_manufactured_qv_time_derivatives:BadExactField', ...
            'exact field diagnostics are not valid.');
    end

    diag = struct();
    diag.q_t_relative_error = q_rel;
    diag.v_t_relative_error = v_rel;
    diag.p_t_relative_error = p_rel;
    diag.q_distance_to_lower = exact.q_margin.min_distance_to_lower;
    diag.div_v_l2 = exact.div_v_l2;
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function [ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(8, 8, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-3, 'rho_s', 1.1, 'eta', 0.6));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2.0e-2));
end

