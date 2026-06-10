function diag = test_BE2_temporal_convergence_velocity_diagnostics()
%TEST_BE2_TEMPORAL_CONVERGENCE_VELOCITY_DIAGNOSTICS Velocity order report.
    report = BE2_temporal_convergence_velocity_diagnostics();
    allowed = {'velocity_appears_second_order', ...
        'velocity_below_second_order_projection_effect_suspected', ...
        'velocity_below_second_order_startup_transient_suspected', ...
        'velocity_below_second_order_reference_not_strong_enough', ...
        'velocity_below_second_order_unresolved', ...
        'non_informative_machine_precision'};

    if ~any(strcmp(report.velocity_order_conclusion, allowed))
        error('test_BE2_temporal_convergence_velocity_diagnostics:BadConclusion', ...
            'unexpected velocity conclusion.');
    end
    vals = [report.v_errors, report.vtilde_errors, report.vprojected_errors, ...
        report.projection_correction_errors, report.div_vprojected_l2, ...
        report.div_vtilde_l2, report.v_component_errors(:).'];
    if any(~isfinite(vals)) || any(vals < 0)
        error('test_BE2_temporal_convergence_velocity_diagnostics:BadValues', ...
            'velocity report diagnostics must be finite and nonnegative.');
    end
    if report.q_margin_min < 0.25 || report.max_div_after_projection > 1.0e-6
        error('test_BE2_temporal_convergence_velocity_diagnostics:BadRunDiagnostics', ...
            'q margin or projected divergence outside thresholds.');
    end
    if contains(report.velocity_order_conclusion, 'below_second_order') && ...
            isempty(report.startup_transient_notes)
        error('test_BE2_temporal_convergence_velocity_diagnostics:MissingCauseNote', ...
            'below-second-order conclusion needs a cause note.');
    end

    diag = struct();
    diag.dt_list = report.dt_list;
    diag.dt_ref = report.dt_ref;
    diag.T = report.T;
    diag.v_errors = report.v_errors;
    diag.vtilde_errors = report.vtilde_errors;
    diag.vprojected_errors = report.vprojected_errors;
    diag.projection_correction_errors = report.projection_correction_errors;
    diag.v_orders = report.v_orders;
    diag.vtilde_orders = report.vtilde_orders;
    diag.vprojected_orders = report.vprojected_orders;
    diag.projection_correction_orders = report.projection_correction_orders;
    diag.velocity_order_conclusion = report.velocity_order_conclusion;
    diag.max_div_after_projection = report.max_div_after_projection;
    diag.q_margin_min = report.q_margin_min;
end
