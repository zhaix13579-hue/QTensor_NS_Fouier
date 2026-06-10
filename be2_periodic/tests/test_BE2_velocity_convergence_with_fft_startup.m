function diag = test_BE2_velocity_convergence_with_fft_startup()
%TEST_BE2_VELOCITY_CONVERGENCE_WITH_FFT_STARTUP Velocity diagnostics with FFT startup.
    report = BE2_velocity_convergence_with_fft_startup();
    if ~strcmp(report.startup_policy, 'fft_first_order_startup')
        error('test_BE2_velocity_convergence_with_fft_startup:BadPolicy', ...
            'report must record FFT startup policy.');
    end
    vals = [report.errors.q_l2, report.errors.v_l2, report.errors.combined_qv_l2, ...
        report.v_orders, report.vtilde_orders, report.vprojected_orders, ...
        report.q_orders, report.combined_qv_orders];
    if any(~isfinite(vals)) || any(vals(1:numel(report.errors.q_l2) * 3) < 0)
        error('test_BE2_velocity_convergence_with_fft_startup:BadValues', ...
            'FFT startup convergence report has invalid values.');
    end
    if report.q_margin.min_distance_to_lower < 0.25 || ...
            report.projection_diagnostics.max_div_after_projection > 1.0e-6
        error('test_BE2_velocity_convergence_with_fft_startup:BadDiagnostics', ...
            'q margin or divergence is outside smoke thresholds.');
    end
    if isempty(report.velocity_order_conclusion)
        error('test_BE2_velocity_convergence_with_fft_startup:MissingConclusion', ...
            'velocity order conclusion is required.');
    end

    diag = struct();
    diag.dt_list = report.dt_list;
    diag.dt_ref = report.dt_ref;
    diag.T = report.T;
    diag.startup_policy = report.startup_policy;
    diag.v_orders = report.v_orders;
    diag.vtilde_orders = report.vtilde_orders;
    diag.vprojected_orders = report.vprojected_orders;
    diag.q_orders = report.q_orders;
    diag.combined_qv_orders = report.combined_qv_orders;
    diag.max_div_after_projection = report.projection_diagnostics.max_div_after_projection;
    diag.q_margin_min = report.q_margin.min_distance_to_lower;
    diag.reference_quality = report.reference_quality;
    diag.velocity_order_conclusion = report.velocity_order_conclusion;
    diag.startup_parameter_warning_present = ~isempty(report.startup_parameter_warning);
end
