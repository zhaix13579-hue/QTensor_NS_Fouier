function diag = test_BE2_compare_startup_parameter_regimes()
%TEST_BE2_COMPARE_STARTUP_PARAMETER_REGIMES Round 32 parameter comparison.
    cmp = BE2_compare_startup_parameter_regimes(struct( ...
        'parameter_compare_Nx', 4, 'parameter_compare_Ny', 4, ...
        'parameter_compare_T', 4.0e-5, ...
        'parameter_compare_ntime_list', [2, 4, 8, 16], ...
        'parameter_compare_startup_dt_list', [1.0e-3, 5.0e-4, 2.5e-4]));
    summary = BE2_startup_consistency_report_summary(cmp);

    norm_idx = find(strcmp(cmp.regimes, 'normalized'), 1);
    cur_idx = find(strcmp(cmp.regimes, 'current'), 1);
    if isempty(norm_idx) || isempty(cur_idx)
        error('test_BE2_compare_startup_parameter_regimes:MissingRegime', ...
            'normalized and current regimes must be compared.');
    end
    if cmp.parameter_warnings(norm_idx) || ~cmp.parameter_warnings(cur_idx)
        error('test_BE2_compare_startup_parameter_regimes:BadWarnings', ...
            'parameter warning must be absent for normalized and present for current.');
    end
    vals = [cmp.startup_q_orders(:); cmp.startup_v_orders(:); ...
        cmp.self_convergence_q_orders(:); cmp.self_convergence_v_orders(:); ...
        cmp.self_convergence_vtilde_orders(:)];
    if any(~isfinite(vals))
        error('test_BE2_compare_startup_parameter_regimes:BadOrders', ...
            'startup and self-convergence orders must be finite in the smoke audit.');
    end
    allowed = ["normalized_startup_improves_consistency", ...
        "parameter_mismatch_explains_first_order_trend", ...
        "parameter_mismatch_not_dominant", ...
        "both_regimes_first_order", "unresolved"];
    if ~any(strcmp(cmp.conclusion, allowed))
        error('test_BE2_compare_startup_parameter_regimes:BadConclusion', ...
            'invalid parameter comparison conclusion.');
    end

    diag = struct();
    diag.regimes = cmp.regimes;
    diag.parameter_warnings = cmp.parameter_warnings;
    diag.startup_q_orders = summary.startup_q_orders;
    diag.startup_v_orders = summary.startup_v_orders;
    diag.self_convergence_q_orders = cmp.self_convergence_q_orders;
    diag.self_convergence_v_orders = cmp.self_convergence_v_orders;
    diag.self_convergence_vtilde_orders = cmp.self_convergence_vtilde_orders;
    diag.self_convergence_combined_qv_orders = cmp.self_convergence_combined_qv_orders;
    diag.conclusion = cmp.conclusion;
end
