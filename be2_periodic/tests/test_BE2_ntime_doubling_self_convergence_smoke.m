function diag = test_BE2_ntime_doubling_self_convergence_smoke()
%TEST_BE2_NTIME_DOUBLING_SELF_CONVERGENCE_SMOKE Round 31 small smoke.
    report = BE2_ntime_doubling_self_convergence_experiment(struct( ...
        'ntime_Nx', 4, 'ntime_Ny', 4, ...
        'ntime_T', 4.0e-5, ...
        'ntime_list', [2, 4, 8, 16], ...
        'ntime_max_steps', 16, ...
        'startup_policy', 'fft_first_order_startup', ...
        'run_spatial_check', false));
    summary = BE2_ntime_doubling_report_summary(report);
    if ~report.reference_free || ~all(report.solver_success)
        error('test_BE2_ntime_doubling_self_convergence_smoke:BadRun', ...
            'self-convergence smoke must run successfully and be reference-free.');
    end
    names = {'q_l2', 'v_l2', 'vtilde_l2', 'combined_qv_l2', ...
        'p_zero_mean_l2', 'gradp_l2'};
    for k = 1:numel(names)
        vals = report.diffs.(names{k});
        if any(~isfinite(vals)) || any(vals < 0)
            error('test_BE2_ntime_doubling_self_convergence_smoke:BadDiffs', ...
                '%s differences must be finite nonnegative.', names{k});
        end
    end
    if ~isfield(report.orders, 'v_l2') || numel(report.orders.v_l2) ~= 2
        error('test_BE2_ntime_doubling_self_convergence_smoke:MissingOrders', ...
            'orders were not computed.');
    end
    if report.q_margin_min < 0.25 || report.max_div_after_projection > 1.0e-6
        error('test_BE2_ntime_doubling_self_convergence_smoke:BadDiagnostics', ...
            'q margin or divergence diagnostics are invalid.');
    end
    allowed = ["qv_appears_second_order_in_self_convergence", ...
        "velocity_below_second_order_in_self_convergence", ...
        "space_error_contamination_suspected", ...
        "solver_tolerance_contamination_suspected", ...
        "non_informative_roundoff_or_nonmonotone", "unresolved"];
    if ~any(strcmp(report.conclusion, allowed))
        error('test_BE2_ntime_doubling_self_convergence_smoke:BadConclusion', ...
            'invalid self-convergence conclusion.');
    end

    diag = struct();
    diag.Nx = report.Nx;
    diag.Ny = report.Ny;
    diag.T = report.T;
    diag.ntime_list = report.ntime_list;
    diag.dt_list = report.dt_list;
    diag.q_diffs = report.diffs.q_l2;
    diag.v_diffs = report.diffs.v_l2;
    diag.vtilde_diffs = report.diffs.vtilde_l2;
    diag.combined_qv_diffs = report.diffs.combined_qv_l2;
    diag.q_orders = report.orders.q_l2;
    diag.v_orders = report.orders.v_l2;
    diag.vtilde_orders = report.orders.vtilde_l2;
    diag.combined_qv_orders = report.orders.combined_qv_l2;
    diag.q_margin_min = summary.q_margin_min;
    diag.max_div_after_projection = summary.max_div_after_projection;
    diag.conclusion = report.conclusion;
end
