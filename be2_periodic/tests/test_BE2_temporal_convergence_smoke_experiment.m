function diag = test_BE2_temporal_convergence_smoke_experiment()
%TEST_BE2_TEMPORAL_CONVERGENCE_SMOKE_EXPERIMENT Small deterministic run.
    report = BE2_temporal_convergence_smoke_experiment();
    summary = BE2_convergence_report_summary(report);

    if ~report.all_success || any(~cellfun(@(x) x.success, report.run_info))
        error('test_BE2_temporal_convergence_smoke_experiment:RunFailed', ...
            'all short smoke runs should complete.');
    end
    if numel(report.dt_list) ~= 3 || report.T ~= 2.0e-5
        error('test_BE2_temporal_convergence_smoke_experiment:BadConfig', ...
            'unexpected default dt_list or T.');
    end
    for k = 1:numel(report.run_info)
        info = report.run_info{k};
        if ~info.all_q_admissible || info.max_div_after_projection > 1.0e-6 || ...
                info.min_q_distance_to_lower < 0.25 || ...
                info.max_residual_reduction_ratio >= 1.0
            error('test_BE2_temporal_convergence_smoke_experiment:BadRunDiagnostics', ...
                'run diagnostics outside smoke thresholds.');
        end
    end
    values = collect_error_values(report.error_series);
    if any(~isfinite(values)) || any(values < 0)
        error('test_BE2_temporal_convergence_smoke_experiment:BadErrors', ...
            'error norms must be finite and nonnegative.');
    end
    if report.is_informative
        if ~report.errors_monotone || ...
                report.error_series.combined_l2(end) > report.error_series.combined_l2(1) * (1 + 1.0e-8)
            error('test_BE2_temporal_convergence_smoke_experiment:NonMonotone', ...
                'informative smoke report should have monotone combined error.');
        end
    elseif ~contains(report.notes, 'not informative')
        error('test_BE2_temporal_convergence_smoke_experiment:BadNotes', ...
            'non-informative smoke report should say so.');
    end
    if ~isfield(report.orders, 'q_l2') || ~isfield(report.orders, 'v_l2') || ...
            ~isfield(report.orders, 'combined_l2')
        error('test_BE2_temporal_convergence_smoke_experiment:MissingOrders', ...
            'observed order fields are missing.');
    end
    if any(~isfinite([summary.min_q_margin, summary.max_div_after_projection, ...
            summary.max_residual_reduction_ratio]))
        error('test_BE2_temporal_convergence_smoke_experiment:BadSummary', ...
            'summary diagnostics contain NaN/Inf.');
    end

    diag = struct();
    diag.T = report.T;
    diag.dt_list = report.dt_list;
    diag.q_l2_errors = report.error_series.q_l2;
    diag.v_l2_errors = report.error_series.v_l2;
    diag.p_l2_errors = report.error_series.p_l2;
    diag.combined_l2_errors = report.error_series.combined_l2;
    diag.q_l2_order = report.orders.q_l2;
    diag.v_l2_order = report.orders.v_l2;
    diag.p_l2_order = report.orders.p_l2;
    diag.combined_l2_order = report.orders.combined_l2;
    diag.is_informative = report.is_informative;
    diag.min_q_margin = summary.min_q_margin;
    diag.max_div_after_projection = summary.max_div_after_projection;
    diag.max_residual_reduction_ratio = summary.max_residual_reduction_ratio;
    diag.notes = summary.notes;
end

function vals = collect_error_values(errors)
    fields = fieldnames(errors);
    vals = [];
    for k = 1:numel(fields)
        vals = [vals, errors.(fields{k})(:)']; %#ok<AGROW>
    end
end
