function diag = test_BE2_spatial_contamination_check_smoke()
%TEST_BE2_SPATIAL_CONTAMINATION_CHECK_SMOKE Round 31 spatial smoke.
    spatial = BE2_spatial_contamination_check(struct( ...
        'spatial_n_list', [4, 6], ...
        'spatial_ntime', 4, ...
        'spatial_T', 4.0e-5, ...
        'ntime_max_steps', 8, ...
        'startup_policy', 'fft_first_order_startup'));
    vals = [spatial.q_l2(:); spatial.v_l2(:); spatial.vtilde_l2(:); ...
        spatial.p_zero_mean_l2(:); spatial.gradp_l2(:)];
    if any(~isfinite(vals)) || any(vals < 0) || ~all(spatial.solver_success)
        error('test_BE2_spatial_contamination_check_smoke:BadSpatialMetrics', ...
            'spatial smoke metrics must be finite and successful.');
    end
    if spatial.q_margin_min < 0.25 || spatial.max_div_after_projection > 1.0e-6
        error('test_BE2_spatial_contamination_check_smoke:BadDiagnostics', ...
            'spatial q margin or divergence diagnostics are invalid.');
    end
    allowed = ["space_error_small_for_n31", "space_error_visible_at_n31", ...
        "need_n63_confirmation", "unresolved"];
    if ~any(strcmp(spatial.spatial_contamination_conclusion, allowed))
        error('test_BE2_spatial_contamination_check_smoke:BadConclusion', ...
            'invalid spatial contamination conclusion.');
    end

    diag = struct();
    diag.n_list = spatial.n_list;
    diag.ntime = spatial.ntime;
    diag.q_l2 = spatial.q_l2;
    diag.v_l2 = spatial.v_l2;
    diag.vtilde_l2 = spatial.vtilde_l2;
    diag.p_zero_mean_l2 = spatial.p_zero_mean_l2;
    diag.gradp_l2 = spatial.gradp_l2;
    diag.q_margin_min = spatial.q_margin_min;
    diag.max_div_after_projection = spatial.max_div_after_projection;
    diag.spatial_contamination_conclusion = spatial.spatial_contamination_conclusion;
end
