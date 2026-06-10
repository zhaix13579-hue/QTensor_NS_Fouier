function diag = test_BE2_compare_unscaled_scaled_gmres_projection_stress()
%TEST_BE2_COMPARE_UNSCALED_SCALED_GMRES_PROJECTION_STRESS Stress scaling diagnostics.
    [op, opts, case_data] = make_stress_operator();
    ctx_before = BE2_make_Q_residual_context_periodic( ...
        case_data.q_cur, case_data.q_prev, case_data.v_cur, case_data.v_prev, ...
        op.ops, case_data.params, opts);
    qbar_raw_before = ctx_before.qbar_raw;

    cmp = BE2_compare_unscaled_scaled_gmres(op, opts);
    summary = BE2_scaling_diagnostics_summary(cmp);
    ctx_after = BE2_make_Q_residual_context_periodic( ...
        case_data.q_cur, case_data.q_prev, case_data.v_cur, case_data.v_prev, ...
        op.ops, case_data.params, opts);
    qbar_raw_error = norm(ctx_after.qbar_raw(:) - qbar_raw_before(:), inf);

    if ctx_before.proj_info.projection_count <= 0
        error('test_BE2_compare_unscaled_scaled_gmres_projection_stress:NoProjection', ...
            'projection-stress case should project closure qbar.');
    end
    if norm(ctx_before.qbar_proj(:) - ctx_before.qbar_raw(:), inf) <= 1.0e-8
        error('test_BE2_compare_unscaled_scaled_gmres_projection_stress:ProjectionPolicy', ...
            'projected qbar should differ from raw qbar.');
    end
    check_comparison(cmp);
    assert_below(qbar_raw_error, 0, 'qbar raw mutation');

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
    diag.projection_count = ctx_before.proj_info.projection_count;
    diag.qbar_raw_mutation_inf = qbar_raw_error;
    diag.q_margin_min_distance_to_lower = summary.q_margin_min_distance_to_lower;
    diag.q_margin_min_distance_to_upper = summary.q_margin_min_distance_to_upper;
    diag.q_margin_close_to_boundary = summary.q_margin_close_to_boundary;
end

function check_comparison(cmp)
    if cmp.has_naninf || ~cmp.scaling.valid
        error('test_BE2_compare_unscaled_scaled_gmres_projection_stress:InvalidComparison', ...
            'comparison contains NaN/Inf or invalid scales.');
    end
    if cmp.unscaled.explicit_linear_residual_ratio >= 1 || ...
            cmp.scaled.explicit_linear_residual_ratio >= 1
        error('test_BE2_compare_unscaled_scaled_gmres_projection_stress:NoDecrease', ...
            'unscaled/scaled linear residual ratios must both be < 1.');
    end
end

function [op, opts, case_data] = make_stress_operator()
    s = load(fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_residual_projection_stress_case_v1.mat'), 'case_data');
    case_data = s.case_data;
    ops = BE2_periodic_operators(case_data.Nx, case_data.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(case_data.opts_relevant);
    opts.gmres_tol = 1.0e-6;
    opts.gmres_maxit = 30;
    op = BE2_make_jvp_operator_periodic( ...
        case_data.U_new_vec, case_data.q_cur, case_data.q_prev, ...
        case_data.v_cur, case_data.v_prev, case_data.p_cur, ops, case_data.params, opts);
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_compare_unscaled_scaled_gmres_projection_stress:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
