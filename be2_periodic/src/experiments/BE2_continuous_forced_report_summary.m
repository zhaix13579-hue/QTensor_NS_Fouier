function summary = BE2_continuous_forced_report_summary(report)
%BE2_CONTINUOUS_FORCED_REPORT_SUMMARY Stable high-level diagnostics.
    if nargin < 1 || ~isstruct(report)
        error('BE2_continuous_forced_report_summary:InvalidReport', ...
            'report must be a struct.');
    end
    summary = struct();
    summary.experiment_name = get_field(report, 'experiment_name', '');
    summary.model = get_field(report, 'model', '');
    summary.Nx = get_field(report, 'Nx', NaN);
    summary.Ny = get_field(report, 'Ny', NaN);
    summary.T = get_field(report, 'T', NaN);
    summary.dt_list = get_field(report, 'dt_list', []);
    summary.q_errors = get_nested(report, {'errors', 'q_l2'}, []);
    summary.v_errors = get_nested(report, {'errors', 'v_l2'}, []);
    summary.vtilde_errors = get_nested(report, {'errors', 'vtilde_l2'}, []);
    summary.p_zero_mean_errors = get_nested(report, {'errors', 'p_zero_mean_l2'}, []);
    summary.gradp_errors = get_nested(report, {'errors', 'gradp_l2'}, []);
    summary.q_orders = get_field(report, 'q_orders', NaN);
    summary.v_orders = get_field(report, 'v_orders', NaN);
    summary.vtilde_orders = get_field(report, 'vtilde_orders', NaN);
    summary.min_q_distance_to_lower = get_nested(report, ...
        {'q_margin_summary', 'min_distance_to_lower'}, NaN);
    summary.max_div_after_projection = get_nested(report, ...
        {'divergence_summary', 'max_div_after_projection'}, NaN);
    summary.solver_success = get_field(report, 'solver_success', []);
    summary.is_informative = get_field(report, 'is_informative', false);
    summary.notes = get_field(report, 'notes', '');
end

function value = get_field(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name)
        value = s.(name);
    end
end

function value = get_nested(s, names, fallback)
    value = fallback;
    cur = s;
    for k = 1:numel(names)
        if ~isstruct(cur) || ~isfield(cur, names{k})
            return;
        end
        cur = cur.(names{k});
    end
    value = cur;
end
