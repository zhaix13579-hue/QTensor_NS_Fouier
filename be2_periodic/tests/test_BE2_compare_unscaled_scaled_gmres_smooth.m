function diag = test_BE2_compare_unscaled_scaled_gmres_smooth()
%TEST_BE2_COMPARE_UNSCALED_SCALED_GMRES_SMOOTH Smooth scaling GMRES diagnostics.
    [op, opts] = make_smooth_operator();
    cmp = BE2_compare_unscaled_scaled_gmres(op, opts);
    summary = BE2_scaling_diagnostics_summary(cmp);

    check_comparison(cmp, 1.0e-6);

    diag = struct();
    diag.unscaled_flag = summary.unscaled_flag;
    diag.unscaled_relres = summary.unscaled_relres;
    diag.unscaled_explicit_linear_residual_ratio = summary.unscaled_explicit_linear_residual_ratio;
    diag.scaled_flag = summary.scaled_flag;
    diag.scaled_relres = summary.scaled_relres;
    diag.scaled_explicit_linear_residual_ratio = summary.scaled_explicit_linear_residual_ratio;
    diag.scaled_over_unscaled_ratio = summary.scaled_over_unscaled_ratio;
    diag.q_scale = summary.q_scale;
    diag.v_scale = summary.v_scale;
    diag.res_q_scale = summary.res_q_scale;
    diag.res_v_scale = summary.res_v_scale;
    diag.recommendation = summary.recommendation;
    diag.q_margin_min_distance_to_lower = summary.q_margin_min_distance_to_lower;
    diag.q_margin_close_to_boundary = summary.q_margin_close_to_boundary;
end

function check_comparison(cmp, floor_tol)
    if cmp.has_naninf || ~cmp.scaling.valid
        error('test_BE2_compare_unscaled_scaled_gmres_smooth:InvalidComparison', ...
            'comparison contains NaN/Inf or invalid scales.');
    end
    if cmp.unscaled.explicit_linear_residual_ratio >= 1 || ...
            cmp.scaled.explicit_linear_residual_ratio >= 1
        error('test_BE2_compare_unscaled_scaled_gmres_smooth:NoDecrease', ...
            'unscaled/scaled linear residual ratios must both be < 1.');
    end
    limit = max(10 * cmp.unscaled.explicit_linear_residual_ratio, floor_tol);
    if cmp.scaled.explicit_linear_residual_ratio > limit
        error('test_BE2_compare_unscaled_scaled_gmres_smooth:ScaledMuchWorse', ...
            'scaled residual ratio %.16e exceeds limit %.16e.', ...
            cmp.scaled.explicit_linear_residual_ratio, limit);
    end
end

function [op, opts] = make_smooth_operator()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'gmres_tol', 1.0e-7, 'gmres_maxit', 30));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
    U0 = BE2_initial_guess_second_order( ...
        fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, ops, params, opts);
    op = BE2_make_jvp_operator_periodic( ...
        U0, fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, ...
        fields.p_cur, ops, params, opts);
end
