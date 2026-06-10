function summary = BE2_full_continuous_forced_report_summary(report)
%BE2_FULL_CONTINUOUS_FORCED_REPORT_SUMMARY Compact Round 30 report view.
    summary = struct();
    summary.experiment_name = report.experiment_name;
    summary.model = report.model;
    summary.Nx = report.Nx;
    summary.Ny = report.Ny;
    summary.T = report.T;
    summary.dt_list = report.dt_list;
    summary.startup_mode = report.startup_mode;
    summary.q_errors = report.q_errors;
    summary.v_errors = report.v_errors;
    summary.vtilde_errors = report.vtilde_errors;
    summary.p_zero_mean_errors = report.p_zero_mean_errors;
    summary.gradp_errors = report.gradp_errors;
    summary.combined_qv_errors = report.combined_qv_errors;
    summary.q_orders = report.q_orders;
    summary.v_orders = report.v_orders;
    summary.vtilde_orders = report.vtilde_orders;
    summary.combined_qv_orders = report.combined_qv_orders;
    summary.solver_success = report.solver_success;
    summary.max_div_after_projection = report.divergence_summary.max_div_after_projection;
    summary.min_q_distance_to_lower = report.q_margin_summary.min_distance_to_lower;
    summary.max_qbar_projection_count = report.projection_summary.max_qbar_projection_count;
    summary.is_informative = report.is_informative;
    summary.notes = report.notes;
end
