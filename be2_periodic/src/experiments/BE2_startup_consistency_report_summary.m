function summary = BE2_startup_consistency_report_summary(report)
%BE2_STARTUP_CONSISTENCY_REPORT_SUMMARY Compact Round 32 report view.
    summary = struct();
    if ~isstruct(report)
        summary.kind = 'unknown';
        return;
    end
    name = get_field(report, 'experiment_name', '');
    summary.experiment_name = name;
    summary.experiment_only = get_field(report, 'experiment_only', true);

    switch name
        case 'startup_one_step_error_audit'
            summary.kind = 'startup_one_step_error_audit';
            summary.dt_list = report.dt_list;
            summary.parameter_regime = report.parameter_regime;
            summary.q_errors = report.q_errors;
            summary.v_errors = report.v_errors;
            summary.vtilde_errors = report.vtilde_errors_if_available;
            summary.p_zero_mean_errors = report.p_zero_mean_errors;
            summary.gradp_errors = report.gradp_errors;
            summary.q_orders = report.q_orders;
            summary.v_orders = report.v_orders;
            summary.vtilde_orders = report.vtilde_orders;
            summary.parameter_warning_present = report.parameter_warning_present;
            summary.max_div_after_projection = report.max_div_after_projection;
            summary.min_q_distance_to_lower = report.q_margin.min_distance_to_lower;
            summary.conclusion = report.conclusion;

        case 'compare_startup_parameter_regimes'
            summary.kind = 'compare_startup_parameter_regimes';
            summary.regimes = report.regimes;
            summary.parameter_warnings = report.parameter_warnings;
            summary.startup_q_orders = report.startup_q_orders;
            summary.startup_v_orders = report.startup_v_orders;
            summary.self_convergence_q_orders = report.self_convergence_q_orders;
            summary.self_convergence_v_orders = report.self_convergence_v_orders;
            summary.self_convergence_vtilde_orders = report.self_convergence_vtilde_orders;
            summary.self_convergence_combined_qv_orders = ...
                report.self_convergence_combined_qv_orders;
            summary.conclusion = report.conclusion;

        case 'exact_history_self_convergence_experiment'
            summary.kind = 'exact_history_self_convergence_experiment';
            summary.ntime_list = report.ntime_list;
            summary.dt_list = report.dt_list;
            summary.q_diffs = report.diffs.q_l2;
            summary.v_diffs = report.diffs.v_l2;
            summary.vtilde_diffs = report.diffs.vtilde_l2;
            summary.combined_qv_diffs = report.diffs.combined_qv_l2;
            summary.q_orders = report.orders.q_l2;
            summary.v_orders = report.orders.v_l2;
            summary.vtilde_orders = report.orders.vtilde_l2;
            summary.combined_qv_orders = report.orders.combined_qv_l2;
            summary.solver_success = report.solver_success;
            summary.max_div_after_projection = report.max_div_after_projection;
            summary.min_q_distance_to_lower = report.q_margin_min;
            summary.conclusion = report.conclusion;

        case 'ntime_doubling_startup_isolation'
            summary.kind = 'ntime_doubling_startup_isolation';
            summary.policies = report.policies;
            summary.ntime_list = report.ntime_list;
            summary.q_orders = report.q_orders;
            summary.v_orders = report.v_orders;
            summary.vtilde_orders = report.vtilde_orders;
            summary.combined_qv_orders = report.combined_qv_orders;
            summary.startup_error_orders = report.startup_error_orders;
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
