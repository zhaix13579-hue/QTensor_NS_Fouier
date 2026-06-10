function diag = test_BE2_pressure_correction_accuracy_experiment()
%TEST_BE2_PRESSURE_CORRECTION_ACCURACY_EXPERIMENT Projection accuracy smoke.
    report = BE2_pressure_correction_accuracy_experiment();
    fields = {'v_l2', 'v_linf', 'p_zero_mean_l2', 'gradp_l2', 'div_v_l2'};
    for k = 1:numel(fields)
        values = report.errors.(fields{k});
        if any(~isfinite(values)) || any(values < 0)
            error('test_BE2_pressure_correction_accuracy_experiment:BadErrorValues', ...
                '%s must be finite and nonnegative.', fields{k});
        end
    end
    if max(report.errors.v_l2) > 1.0e-12 || ...
            max(report.errors.p_zero_mean_l2) > 1.0e-11 || ...
            max(report.max_div_vprojected_l2) > 1.0e-10
        error('test_BE2_pressure_correction_accuracy_experiment:TooLarge', ...
            'projection manufactured errors should be near roundoff.');
    end
    if ~report.projection_exact_to_roundoff || ...
            ~strcmp(report.velocity_order_interpretation, ...
            'non_informative_machine_precision_projection_exact')
        error('test_BE2_pressure_correction_accuracy_experiment:BadInterpretation', ...
            'roundoff-limited projection exactness should be reported explicitly.');
    end

    diag = struct();
    diag.dt_list = report.dt_list;
    diag.v_l2_errors = report.errors.v_l2;
    diag.p_zero_mean_l2_errors = report.errors.p_zero_mean_l2;
    diag.gradp_l2_errors = report.errors.gradp_l2;
    diag.max_div_vprojected_l2 = max(report.max_div_vprojected_l2);
    diag.projection_exact_to_roundoff = report.projection_exact_to_roundoff;
    diag.velocity_order_interpretation = report.velocity_order_interpretation;
end
