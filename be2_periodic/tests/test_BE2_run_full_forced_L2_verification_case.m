function diag = test_BE2_run_full_forced_L2_verification_case()
%TEST_BE2_RUN_FULL_FORCED_L2_VERIFICATION_CASE One Round 34 case smoke.
    cases = BE2_l2_verification_case_family(struct('l2_case_Nx', 4, ...
        'l2_case_Ny', 4));
    opts = struct('l2_verification_Nx', 4, 'l2_verification_Ny', 4, ...
        'l2_verification_T', 2.0e-3, 'l2_verification_ntime', 4, ...
        'l2_startup_mode', 'matched_full_parameter_startup');
    run = BE2_run_full_forced_L2_verification_case(cases(3), opts);

    vals = [run.q_l2, run.v_l2, run.vtilde_l2, run.combined_qv_l2, ...
        run.p_zero_mean_l2, run.gradp_l2];
    if any(~isfinite(vals))
        error('test_BE2_run_full_forced_L2_verification_case:NonfiniteErrors', ...
            'L2 verification errors must be finite.');
    end
    expected_combined = sqrt(run.q_l2.^2 + run.v_l2.^2);
    if abs(run.combined_qv_l2 - expected_combined) > 1.0e-14
        error('test_BE2_run_full_forced_L2_verification_case:CombinedIncludesPressure', ...
            'combined_qv_l2 must be sqrt(q_l2^2 + v_l2^2).');
    end
    if ~run.q_admissible || run.q_margin.min_distance_to_lower <= 0
        error('test_BE2_run_full_forced_L2_verification_case:QNotAdmissible', ...
            'final q must be admissible.');
    end
    if run.max_div_after_projection > 1.0e-6
        error('test_BE2_run_full_forced_L2_verification_case:LargeDivergence', ...
            'projected velocity divergence is too large.');
    end
    if ~run.pressure_diagnostic_only || ~run.no_production_claim
        error('test_BE2_run_full_forced_L2_verification_case:BadPolicyFlags', ...
            'Round 34 run must remain diagnostic/experiment-only.');
    end

    diag = struct();
    diag.case_name = run.case_name;
    diag.startup_mode = run.startup_mode;
    diag.q_l2 = run.q_l2;
    diag.v_l2 = run.v_l2;
    diag.vtilde_l2 = run.vtilde_l2;
    diag.combined_qv_l2 = run.combined_qv_l2;
    diag.p_zero_mean_l2 = run.p_zero_mean_l2;
    diag.gradp_l2 = run.gradp_l2;
    diag.max_div_after_projection = run.max_div_after_projection;
    diag.q_distance_to_lower = run.q_margin.min_distance_to_lower;
    diag.solver_success = run.solver_success;
end
