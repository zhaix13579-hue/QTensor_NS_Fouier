function diag = test_BE2_compare_startup_L2_consistency()
%TEST_BE2_COMPARE_STARTUP_L2_CONSISTENCY Compare startup policies.
    cmp = BE2_compare_startup_L2_consistency(struct( ...
        'startup_L2_compare_Nx', 4, ...
        'startup_L2_compare_Ny', 4, ...
        'startup_L2_compare_dt_list', [1.0e-3, 5.0e-4, 2.5e-4]));
    summary = BE2_round33_report_summary(cmp);

    required = {'fft_first_order_startup', 'full_parameter_first_order_startup'};
    if ~all(ismember(required, cmp.policies))
        error('test_BE2_compare_startup_L2_consistency:MissingPolicy', ...
            'comparison must include FFT and full-parameter startup policies.');
    end
    vals = [cmp.q_l2_orders(:); cmp.v_l2_orders(:); cmp.combined_qv_l2_orders(:)];
    if any(~isfinite(vals))
        error('test_BE2_compare_startup_L2_consistency:NonFiniteOrders', ...
            'startup L2 comparison produced nonfinite q/v/combined orders.');
    end
    allowed = ["full_parameter_startup_improves_L2_consistency", ...
        "all_startups_first_order", ...
        "startup_difference_not_dominant", ...
        "unresolved"];
    if ~any(strcmp(cmp.conclusion, allowed))
        error('test_BE2_compare_startup_L2_consistency:BadConclusion', ...
            'invalid startup L2 comparison conclusion.');
    end

    diag = struct();
    diag.policies = strjoin(summary.policies, ',');
    diag.q_l2_orders = summary.q_l2_orders;
    diag.v_l2_orders = summary.v_l2_orders;
    diag.vtilde_l2_orders = summary.vtilde_l2_orders;
    diag.combined_qv_l2_orders = summary.combined_qv_l2_orders;
    diag.conclusion = summary.conclusion;
end
