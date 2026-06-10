function summary = BE2_round33_report_summary(report)
%BE2_ROUND33_REPORT_SUMMARY Compact views for Round 33 experiment reports.
    summary = struct();
    if ~isstruct(report)
        summary.kind = 'unknown';
        return;
    end
    name = get_field(report, 'experiment_name', '');
    summary.experiment_name = name;
    summary.experiment_only = get_field(report, 'experiment_only', true);

    switch name
        case 'full_parameter_startup_one_step_L2_audit'
            summary.kind = name;
            summary.dt_list = report.dt_list;
            summary.q_l2_errors = report.q_l2_errors;
            summary.v_l2_errors = report.v_l2_errors;
            summary.vtilde_l2_errors = report.vtilde_l2_errors;
            summary.combined_qv_l2_errors = report.combined_qv_l2_errors;
            summary.q_l2_orders = report.q_l2_orders;
            summary.v_l2_orders = report.v_l2_orders;
            summary.vtilde_l2_orders = report.vtilde_l2_orders;
            summary.combined_qv_l2_orders = report.combined_qv_l2_orders;
            summary.pressure_diagnostic_orders = report.pressure_diagnostic_orders;
            summary.max_div_after_projection = report.max_div_after_projection;
            summary.min_q_distance_to_lower = report.q_margin.min_distance_to_lower;
            summary.solver_success = report.solver_success;
            summary.conclusion = report.conclusion;

        case 'compare_startup_L2_consistency'
            summary.kind = name;
            summary.policies = report.policies;
            summary.q_l2_orders = report.q_l2_orders;
            summary.v_l2_orders = report.v_l2_orders;
            summary.vtilde_l2_orders = report.vtilde_l2_orders;
            summary.combined_qv_l2_orders = report.combined_qv_l2_orders;
            summary.conclusion = report.conclusion;

        case 'ntime_doubling_with_full_parameter_startup'
            summary.kind = name;
            summary.ntime_list = report.ntime_list;
            summary.dt_list = report.dt_list;
            summary.q_l2_diffs = report.diffs.q_l2;
            summary.v_l2_diffs = report.diffs.v_l2;
            summary.vtilde_l2_diffs = report.diffs.vtilde_l2;
            summary.combined_qv_l2_diffs = report.diffs.combined_qv_l2;
            summary.q_l2_orders = report.orders.q_l2;
            summary.v_l2_orders = report.orders.v_l2;
            summary.vtilde_l2_orders = report.orders.vtilde_l2;
            summary.combined_qv_l2_orders = report.orders.combined_qv_l2;
            summary.pressure_diagnostics = report.pressure_diagnostics;
            summary.conclusion = report.conclusion;

        otherwise
            summary.kind = 'generic';
            if isfield(report, 'conclusion')
                summary.conclusion = report.conclusion;
            end
    end
end

function value = get_field(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end
