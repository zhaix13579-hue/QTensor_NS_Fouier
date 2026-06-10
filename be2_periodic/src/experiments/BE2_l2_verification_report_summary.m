function summary = BE2_l2_verification_report_summary(report)
%BE2_L2_VERIFICATION_REPORT_SUMMARY Compact Round 34 L2 report summary.
    summary = struct();
    if ~isstruct(report)
        summary.kind = 'unknown';
        return;
    end
    summary.experiment_name = get_field(report, 'experiment_name', '');
    summary.experiment_only = get_field(report, 'experiment_only', true);
    summary.startup_mode = get_field(report, 'startup_mode', '');
    summary.startup_policy = get_field(report, 'startup_policy', '');
    summary.primary_metrics = get_field(report, 'primary_metrics', ...
        {'q_l2', 'v_l2', 'vtilde_l2', 'combined_qv_l2'});
    summary.pressure_diagnostic_only = get_field(report, ...
        'pressure_diagnostic_only', true);
    summary.case_name = get_field(report, 'case_name', ...
        get_field(report, 'primary_case_name', ''));
    summary.Nx = get_field(report, 'Nx', NaN);
    summary.Ny = get_field(report, 'Ny', NaN);
    summary.T = get_field(report, 'T', NaN);
    summary.ntime_list = get_field(report, 'ntime_list', []);
    summary.dt_list = get_field(report, 'dt_list', []);
    summary.errors = get_field(report, 'errors', struct());
    summary.orders = get_field(report, 'orders', struct());
    summary.acceptance = get_field(report, 'acceptance', struct());
    summary.conclusion = get_field(report, 'conclusion', '');
    if isfield(report, 'exact_history_control')
        summary.exact_history_orders = report.exact_history_control.orders;
    end
    if isfield(report, 'complete_scheme_cases')
        summary.complete_case_count = numel(report.complete_scheme_cases);
        names = cell(1, numel(report.complete_scheme_cases));
        for k = 1:numel(report.complete_scheme_cases)
            names{k} = report.complete_scheme_cases(k).case_name;
        end
        summary.complete_case_names = names;
    end
end

function value = get_field(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end
