function diag = test_BE2_compare_startup_policies_convergence()
%TEST_BE2_COMPARE_STARTUP_POLICIES_CONVERGENCE Compare startup policies.
    cmp = BE2_compare_startup_policies_convergence();
    required = {'legacy_smoke_startup', 'first_order_startup', 'fft_first_order_startup'};
    allowed = {'fft_startup_improves_velocity_order', ...
        'startup_policy_not_dominant', 'legacy_startup_worse', ...
        'fft_startup_problem_detected', 'unresolved'};
    if ~all(ismember(required, cmp.policies))
        error('test_BE2_compare_startup_policies_convergence:MissingPolicy', ...
            'comparison did not include all required policies.');
    end
    if ~any(strcmp(cmp.startup_policy_conclusion, allowed))
        error('test_BE2_compare_startup_policies_convergence:BadConclusion', ...
            'unexpected startup comparison conclusion.');
    end
    vals = [cmp.q_orders(:); cmp.v_orders(:); cmp.vtilde_orders(:); ...
        cmp.vprojected_orders(:); cmp.combined_qv_orders(:); ...
        cmp.div_after_projection(:); cmp.q_margin(:)];
    if any(~isfinite(vals))
        error('test_BE2_compare_startup_policies_convergence:NonFinite', ...
            'startup comparison contains non-finite diagnostics.');
    end
    if any(cmp.q_margin < 0.25) || any(cmp.div_after_projection > 1.0e-6)
        error('test_BE2_compare_startup_policies_convergence:BadRunDiagnostics', ...
            'startup comparison q margin or divergence outside thresholds.');
    end

    diag = struct();
    diag.policies = strjoin(cmp.policies, ',');
    diag.v_last_orders = cmp.v_last_orders;
    diag.q_last_orders = cmp.q_last_orders;
    diag.startup_residuals = cmp.startup_residuals;
    diag.startup_policy_conclusion = cmp.startup_policy_conclusion;
end
