function diag = test_BE2_exact_state_truncation_residual_scaling()
%TEST_BE2_EXACT_STATE_TRUNCATION_RESIDUAL_SCALING Full BE2 scaling audit.
    report = BE2_exact_state_truncation_residual_scaling();
    summary = BE2_full_be2_truncation_report_summary(report);
    fields = {'RQ_norm', 'Rv_norm', 'R_norm'};
    for k = 1:numel(fields)
        values = report.residuals.(fields{k});
        if any(~isfinite(values)) || any(values <= 0)
            error('test_BE2_exact_state_truncation_residual_scaling:BadResiduals', ...
                '%s must be finite positive.', fields{k});
        end
    end
    if any(report.projection_count ~= 0) || any(report.forcing_projection_count ~= 0)
        error('test_BE2_exact_state_truncation_residual_scaling:ProjectionLimiter', ...
            'qbar projection must not trigger in interior audit.');
    end
    if report.q_margin_summary.min_distance_to_lower < 0.30 || ...
            report.divergence_summary.max_div_vprojected_l2 > 1.0e-12
        error('test_BE2_exact_state_truncation_residual_scaling:BadDiagnostics', ...
            'q margin or projected divergence diagnostics are invalid.');
    end
    if ~isfield(report.orders, 'R_norm') || isempty(report.orders.R_norm)
        error('test_BE2_exact_state_truncation_residual_scaling:MissingOrders', ...
            'residual scaling orders were not reported.');
    end

    diag = struct();
    diag.dt_list = report.dt_list;
    diag.RQ_norm = report.residuals.RQ_norm;
    diag.Rv_norm = report.residuals.Rv_norm;
    diag.R_norm = report.residuals.R_norm;
    diag.RQ_orders = summary.RQ_orders;
    diag.Rv_orders = summary.Rv_orders;
    diag.R_orders = summary.R_orders;
    diag.RQ_over_dt_orders = summary.RQ_over_dt_orders;
    diag.Rv_over_dt_orders = summary.Rv_over_dt_orders;
    diag.R_over_dt_orders = summary.R_over_dt_orders;
    diag.projection_count = summary.projection_count;
    diag.min_q_distance_to_lower = summary.min_q_distance_to_lower;
    diag.max_div_vprojected_l2 = summary.max_div_vprojected_l2;
    diag.scaling_conclusion = summary.scaling_conclusion;
end

