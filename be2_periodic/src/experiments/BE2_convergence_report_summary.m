function summary = BE2_convergence_report_summary(report)
%BE2_CONVERGENCE_REPORT_SUMMARY Compact high-level convergence diagnostics.
    summary = struct();
    summary.dt_list = report.dt_list;
    summary.T = report.T;
    summary.Nx = report.Nx;
    summary.Ny = report.Ny;
    summary.errors = report.error_series;
    summary.orders = report.orders;
    summary.is_informative = report.is_informative;
    summary.min_q_margin = min_cell_field(report.run_info, 'min_q_distance_to_lower');
    summary.max_div_after_projection = max_cell_field(report.run_info, 'max_div_after_projection');
    summary.max_residual_reduction_ratio = max_cell_field(report.run_info, 'max_residual_reduction_ratio');
    summary.all_success = report.all_success;
    summary.errors_monotone = report.errors_monotone;
    summary.notes = report.notes;
end

function value = min_cell_field(c, name)
    vals = NaN(numel(c), 1);
    for k = 1:numel(c)
        vals(k) = c{k}.(name);
    end
    value = min(vals);
end

function value = max_cell_field(c, name)
    vals = NaN(numel(c), 1);
    for k = 1:numel(c)
        vals(k) = c{k}.(name);
    end
    value = max(vals);
end
