function summary = BE2_convergence_report_schema_v2(report)
%BE2_CONVERGENCE_REPORT_SCHEMA_V2 Compact q/v-primary convergence summary.
    summary = struct();
    summary.version = report.version;
    summary.protocol = report.protocol;
    summary.primary_metric = report.primary_metric;
    summary.startup_policy = report.startup_policy;
    summary.dt_list = report.dt_list;
    summary.dt_ref = report.dt_ref;
    summary.T = report.T;
    summary.Nx = report.Nx;
    summary.Ny = report.Ny;
    summary.errors = report.errors;
    summary.orders = report.orders;
    summary.primary_orders = report.primary_orders;
    summary.pressure_notes = report.pressure_notes;
    summary.is_velocity_informative = report.is_velocity_informative;
    summary.is_pressure_informative = report.is_pressure_informative;
    summary.reference_quality = report.reference_quality;
    summary.min_q_margin = min_cell_field(report.run_info, 'min_q_distance_to_lower');
    summary.max_div_after_projection = max_cell_field(report.run_info, 'max_div_after_projection');
    summary.max_residual_reduction_ratio = max_cell_field(report.run_info, 'max_residual_reduction_ratio');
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
