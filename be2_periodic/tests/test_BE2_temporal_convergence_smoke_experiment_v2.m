function diag = test_BE2_temporal_convergence_smoke_experiment_v2()
%TEST_BE2_TEMPORAL_CONVERGENCE_SMOKE_EXPERIMENT_V2 q/v-focused protocol.
    report = BE2_temporal_convergence_smoke_experiment_v2();
    summary = BE2_convergence_report_schema_v2(report);

    if ~report.all_success || ~strcmp(report.primary_metric, 'combined_qv_l2') || ...
            ~strcmp(report.startup_policy, 'fft_first_order_startup')
        error('test_BE2_temporal_convergence_smoke_experiment_v2:BadProtocol', ...
            'v2 protocol metadata is incorrect.');
    end
    if ~strcmp(report.reference_quality, 'stronger_smoke_reference') || ...
            report.dt_ref ~= min(report.dt_list) / 2
        error('test_BE2_temporal_convergence_smoke_experiment_v2:BadReference', ...
            'v2 should use an extra-fine smoke reference by default.');
    end
    fields = {'q_l2', 'v_l2', 'combined_qv_l2', 'p_zero_mean_l2', 'gradp_l2'};
    for k = 1:numel(fields)
        name = fields{k};
        values = report.errors.(name);
        if any(~isfinite(values)) || any(values < 0)
            error('test_BE2_temporal_convergence_smoke_experiment_v2:BadError', ...
                '%s contains invalid values.', name);
        end
    end
    expected_qv = sqrt(report.errors.q_l2.^2 + report.errors.v_l2.^2);
    if norm(report.errors.combined_qv_l2 - expected_qv, inf) > 1.0e-20
        error('test_BE2_temporal_convergence_smoke_experiment_v2:PressureContamination', ...
            'combined_qv_l2 must contain only q and v.');
    end
    if any(report.errors.combined_with_pressure_l2 <= report.errors.combined_qv_l2)
        error('test_BE2_temporal_convergence_smoke_experiment_v2:MissingPressureDiagnostic', ...
            'combined_with_pressure_l2 should expose separate pressure contribution.');
    end
    if summary.max_div_after_projection > 1.0e-6 || summary.min_q_margin < 0.25
        error('test_BE2_temporal_convergence_smoke_experiment_v2:BadRunDiagnostics', ...
            'q margin or divergence diagnostics outside smoke thresholds.');
    end
    if is_monotone(report.errors.q_l2) && is_monotone(report.errors.v_l2) && ...
            ~report.is_velocity_informative
        error('test_BE2_temporal_convergence_smoke_experiment_v2:InformativeFlag', ...
            'monotone q/v errors should mark velocity-focused diagnostics informative.');
    end
    if ~contains(report.pressure_notes, 'diagnostic-only') || ...
            ~contains(report.notes, 'not a production-grade')
        error('test_BE2_temporal_convergence_smoke_experiment_v2:BadNotes', ...
            'report must separate pressure diagnostics and avoid production claims.');
    end

    diag = struct();
    diag.T = report.T;
    diag.dt_list = report.dt_list;
    diag.dt_ref = report.dt_ref;
    diag.q_l2_errors = report.errors.q_l2;
    diag.v_l2_errors = report.errors.v_l2;
    diag.combined_qv_l2_errors = report.errors.combined_qv_l2;
    diag.p_zero_mean_l2_errors = report.errors.p_zero_mean_l2;
    diag.gradp_l2_errors = report.errors.gradp_l2;
    diag.q_l2_orders = report.orders.q_l2;
    diag.v_l2_orders = report.orders.v_l2;
    diag.combined_qv_l2_orders = report.orders.combined_qv_l2;
    diag.p_zero_mean_l2_orders = report.orders.p_zero_mean_l2;
    diag.gradp_l2_orders = report.orders.gradp_l2;
    diag.is_velocity_informative = report.is_velocity_informative;
    diag.is_pressure_informative = report.is_pressure_informative;
    diag.min_q_margin = summary.min_q_margin;
    diag.max_div_after_projection = summary.max_div_after_projection;
    diag.reference_quality = report.reference_quality;
    diag.startup_policy = report.startup_policy;
    diag.startup_parameter_warning_present = ~isempty(report.startup_parameter_warning);
    diag.notes = report.notes;
end

function tf = is_monotone(values)
    tf = all(diff(values(:)) <= 1.0e-8 * max(1, values(1)));
end
