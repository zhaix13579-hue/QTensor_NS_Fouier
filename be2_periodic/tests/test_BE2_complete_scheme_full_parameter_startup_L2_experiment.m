function diag = test_BE2_complete_scheme_full_parameter_startup_L2_experiment()
%TEST_BE2_COMPLETE_SCHEME_FULL_PARAMETER_STARTUP_L2_EXPERIMENT Round 34 smoke.
    opts = struct('l2_verification_Nx', 4, 'l2_verification_Ny', 4, ...
        'l2_verification_T', 2.0e-3, 'l2_ntime_list', [2, 4, 8], ...
        'l2_case_names', {{'case_03_mixed_qv_coupled'}});
    report = BE2_complete_scheme_full_parameter_startup_L2_experiment(opts);

    required_order_fields = {'q_l2', 'v_l2', 'vtilde_l2', ...
        'combined_qv_l2', 'p_zero_mean_l2', 'gradp_l2'};
    for k = 1:numel(required_order_fields)
        name = required_order_fields{k};
        if ~isfield(report.orders, name)
            error('test_BE2_complete_scheme_full_parameter_startup_L2_experiment:MissingOrder', ...
                'missing orders.%s.', name);
        end
    end
    if ~all(diff(report.errors.q_l2) < 0) || ...
            ~all(diff(report.errors.v_l2) < 0) || ...
            ~all(diff(report.errors.combined_qv_l2) < 0)
        error('test_BE2_complete_scheme_full_parameter_startup_L2_experiment:NonmonotoneErrors', ...
            'primary L2 errors should decrease on the smoke grid.');
    end
    combined_expected = sqrt(report.errors.q_l2.^2 + report.errors.v_l2.^2);
    if max(abs(report.errors.combined_qv_l2 - combined_expected)) > 1.0e-14
        error('test_BE2_complete_scheme_full_parameter_startup_L2_experiment:PressureInCombined', ...
            'combined_qv_l2 must exclude pressure.');
    end
    legal = {'complete_scheme_startup_L2_second_order_verified', ...
        'body_scheme_L2_second_order_but_complete_startup_unresolved', ...
        'solver_or_diagnostics_failed', 'L2_second_order_unresolved'};
    if ~any(strcmp(report.conclusion, legal))
        error('test_BE2_complete_scheme_full_parameter_startup_L2_experiment:BadConclusion', ...
            'illegal conclusion "%s".', report.conclusion);
    end
    if ~report.pressure_diagnostic_only || ~report.no_production_claim
        error('test_BE2_complete_scheme_full_parameter_startup_L2_experiment:BadPolicyFlags', ...
            'report must remain L2 diagnostic-only and non-production.');
    end

    diag = struct();
    diag.case_name = report.primary_case_name;
    diag.ntime_list = report.ntime_list;
    diag.q_l2_errors = report.errors.q_l2;
    diag.v_l2_errors = report.errors.v_l2;
    diag.vtilde_l2_errors = report.errors.vtilde_l2;
    diag.combined_qv_l2_errors = report.errors.combined_qv_l2;
    diag.q_l2_orders = report.orders.q_l2;
    diag.v_l2_orders = report.orders.v_l2;
    diag.vtilde_l2_orders = report.orders.vtilde_l2;
    diag.combined_qv_l2_orders = report.orders.combined_qv_l2;
    diag.acceptance_pass = report.acceptance.primary_L2_pass;
    diag.conclusion = report.conclusion;
end
