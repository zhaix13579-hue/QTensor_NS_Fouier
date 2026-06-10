function summary = BE2_full_be2_truncation_report_summary(report)
%BE2_FULL_BE2_TRUNCATION_REPORT_SUMMARY Stable high-level audit summary.
    if nargin < 1 || ~isstruct(report)
        error('BE2_full_be2_truncation_report_summary:InvalidReport', ...
            'report must be a struct.');
    end
    summary = struct();
    summary.experiment_name = get_field(report, 'experiment_name', '');
    summary.model = get_field(report, 'model', '');
    summary.Nx = get_field(report, 'Nx', NaN);
    summary.Ny = get_field(report, 'Ny', NaN);
    summary.tn = get_field(report, 'tn', NaN);
    summary.dt_list = get_field(report, 'dt_list', []);
    summary.RQ_norm = get_nested(report, {'residuals', 'RQ_norm'}, []);
    summary.Rv_norm = get_nested(report, {'residuals', 'Rv_norm'}, []);
    summary.R_norm = get_nested(report, {'residuals', 'R_norm'}, []);
    summary.RQ_norm_over_dt = get_nested(report, {'residuals_over_dt', 'RQ_norm_over_dt'}, []);
    summary.Rv_norm_over_dt = get_nested(report, {'residuals_over_dt', 'Rv_norm_over_dt'}, []);
    summary.R_norm_over_dt = get_nested(report, {'residuals_over_dt', 'R_norm_over_dt'}, []);
    summary.RQ_orders = get_nested(report, {'orders', 'RQ_norm'}, []);
    summary.Rv_orders = get_nested(report, {'orders', 'Rv_norm'}, []);
    summary.R_orders = get_nested(report, {'orders', 'R_norm'}, []);
    summary.RQ_over_dt_orders = get_nested(report, {'orders_over_dt', 'RQ_norm_over_dt'}, []);
    summary.Rv_over_dt_orders = get_nested(report, {'orders_over_dt', 'Rv_norm_over_dt'}, []);
    summary.R_over_dt_orders = get_nested(report, {'orders_over_dt', 'R_norm_over_dt'}, []);
    summary.projection_count = get_field(report, 'projection_count', []);
    summary.forcing_projection_count = get_field(report, 'forcing_projection_count', []);
    summary.min_q_distance_to_lower = get_nested(report, ...
        {'q_margin_summary', 'min_distance_to_lower'}, NaN);
    summary.max_div_vprojected_l2 = get_nested(report, ...
        {'divergence_summary', 'max_div_vprojected_l2'}, NaN);
    summary.scaling_conclusion = get_field(report, 'scaling_conclusion', '');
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
