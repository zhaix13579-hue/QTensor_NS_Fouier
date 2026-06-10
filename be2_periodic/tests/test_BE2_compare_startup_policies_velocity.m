function diag = test_BE2_compare_startup_policies_velocity()
%TEST_BE2_COMPARE_STARTUP_POLICIES_VELOCITY Startup policy smoke comparison.
    cmp = BE2_compare_startup_policies_velocity();
    allowed = {'fft_startup_improves_velocity_order', ...
        'startup_policy_not_dominant', 'legacy_startup_worse', ...
        'fft_startup_problem_detected', 'unresolved'};
    required = {'constant_history', 'first_order_startup', 'fft_first_order_startup'};
    if ~all(ismember(required, cmp.policies))
        error('test_BE2_compare_startup_policies_velocity:BadPolicies', ...
            'unexpected startup policies.');
    end
    if ~any(strcmp(cmp.startup_policy_conclusion, allowed))
        error('test_BE2_compare_startup_policies_velocity:BadConclusion', ...
            'unexpected startup policy conclusion.');
    end
    vals = [cmp.v_orders(:); cmp.q_orders(:); cmp.v_order_difference];
    if any(~isfinite(vals))
        error('test_BE2_compare_startup_policies_velocity:NonFinite', ...
            'startup comparison orders must be finite.');
    end

    diag = struct();
    diag.policies = strjoin(cmp.policies, ',');
    diag.v_last_orders = cmp.v_last_orders;
    diag.q_last_orders = cmp.q_last_orders;
    diag.v_order_difference = cmp.v_order_difference;
    diag.startup_policy_conclusion = cmp.startup_policy_conclusion;
end
