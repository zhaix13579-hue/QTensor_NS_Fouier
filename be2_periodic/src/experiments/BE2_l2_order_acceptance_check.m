function accept = BE2_l2_order_acceptance_check(report, opts)
%BE2_L2_ORDER_ACCEPTANCE_CHECK L2-only Round 34 acceptance criteria.
%   Pressure diagnostics are intentionally excluded from pass/fail.
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    lower = get_option(opts, 'primary_order_lower_bound', 1.85);
    upper = get_option(opts, 'primary_order_upper_bound', 2.15);
    div_tol = get_option(opts, 'l2_divergence_tolerance', 1.0e-6);

    orders = get_report_orders(report);
    errors = get_report_errors(report);
    diagnostics = get_report_diagnostics(report);

    q_order = last_valid(orders.q_l2);
    v_order = last_valid(orders.v_l2);
    qv_order = last_valid(orders.combined_qv_l2);
    vtilde_order = last_valid(orders.vtilde_l2);

    q_pass = isfinite(q_order) && q_order >= lower && q_order <= upper;
    v_pass = isfinite(v_order) && v_order >= lower && v_order <= upper;
    qv_pass = isfinite(qv_order) && qv_order >= lower && qv_order <= upper;
    monotone = errors_monotone(errors, {'q_l2', 'v_l2', 'combined_qv_l2'});
    qbar_ok = diagnostics.max_qbar_projection_count == 0;
    q_ok = diagnostics.q_admissible;
    div_ok = diagnostics.max_div_after_projection <= div_tol;
    solver_ok = all(diagnostics.solver_success(:));

    warning_list = {};
    if ~monotone
        warning_list{end + 1} = 'primary_errors_not_monotone_decreasing'; %#ok<AGROW>
    end
    if ~isfinite(vtilde_order) || vtilde_order < lower
        warning_list{end + 1} = 'vtilde_order_below_observation_bound'; %#ok<AGROW>
    end
    if ~qbar_ok
        warning_list{end + 1} = 'qbar_projection_count_nonzero'; %#ok<AGROW>
    end
    if ~div_ok
        warning_list{end + 1} = 'divergence_after_projection_large'; %#ok<AGROW>
    end

    primary_pass = q_pass && v_pass && qv_pass && monotone && qbar_ok && ...
        q_ok && div_ok && solver_ok;

    accept = struct();
    accept.primary_L2_pass = primary_pass;
    accept.q_L2_pass = q_pass;
    accept.v_L2_pass = v_pass;
    accept.combined_qv_L2_pass = qv_pass;
    accept.vtilde_L2_observed_order = vtilde_order;
    accept.primary_order_lower_bound = lower;
    accept.primary_order_upper_bound = upper;
    accept.last_valid_orders = struct('q_l2', q_order, 'v_l2', v_order, ...
        'vtilde_l2', vtilde_order, 'combined_qv_l2', qv_order);
    accept.errors_monotone_decreasing = monotone;
    accept.qbar_projection_count_zero = qbar_ok;
    accept.q_admissible = q_ok;
    accept.divergence_after_projection_small = div_ok;
    accept.solver_success_all = solver_ok;
    accept.pressure_diagnostic_only = true;
    accept.pressure_orders_observed = struct('p_zero_mean_l2', ...
        last_valid(orders.p_zero_mean_l2), 'gradp_l2', ...
        last_valid(orders.gradp_l2));
    accept.warning_list = warning_list;
    accept.reason = acceptance_reason(accept);
end

function orders = get_report_orders(report)
    names = {'q_l2', 'v_l2', 'vtilde_l2', 'combined_qv_l2', ...
        'p_zero_mean_l2', 'gradp_l2'};
    orders = struct();
    for k = 1:numel(names)
        orders.(names{k}) = NaN;
    end
    if isstruct(report) && isfield(report, 'orders') && isstruct(report.orders)
        for k = 1:numel(names)
            if isfield(report.orders, names{k})
                orders.(names{k}) = report.orders.(names{k});
            end
        end
    end
end

function errors = get_report_errors(report)
    names = {'q_l2', 'v_l2', 'vtilde_l2', 'combined_qv_l2', ...
        'p_zero_mean_l2', 'gradp_l2'};
    errors = struct();
    for k = 1:numel(names)
        errors.(names{k}) = NaN;
    end
    if isstruct(report) && isfield(report, 'errors') && isstruct(report.errors)
        for k = 1:numel(names)
            if isfield(report.errors, names{k})
                errors.(names{k}) = report.errors.(names{k});
            end
        end
    end
end

function diag = get_report_diagnostics(report)
    diag = struct('max_qbar_projection_count', 0, ...
        'q_admissible', true, 'max_div_after_projection', 0, ...
        'solver_success', true);
    if ~isstruct(report)
        return;
    end
    diag.max_qbar_projection_count = numeric_field(report, ...
        'max_qbar_projection_count', numeric_field_nested(report, ...
        {'projection_summary', 'max_qbar_projection_count'}, 0));
    diag.max_div_after_projection = numeric_field(report, ...
        'max_div_after_projection', numeric_field_nested(report, ...
        {'divergence_summary', 'max_div_after_projection'}, 0));
    diag.q_admissible = logical_field(report, 'q_admissible', true);
    if isfield(report, 'q_margin_summary') && isstruct(report.q_margin_summary) && ...
            isfield(report.q_margin_summary, 'min_distance_to_lower')
        diag.q_admissible = diag.q_admissible && ...
            report.q_margin_summary.min_distance_to_lower > 0;
    end
    if isfield(report, 'solver_success')
        diag.solver_success = logical(report.solver_success);
    end
end

function tf = errors_monotone(errors, names)
    tf = true;
    for k = 1:numel(names)
        x = errors.(names{k});
        x = x(isfinite(x));
        if numel(x) >= 2
            tf = tf && all(diff(x) < 0);
        end
    end
end

function reason = acceptance_reason(accept)
    if accept.primary_L2_pass
        reason = 'primary_q_v_combined_L2_orders_pass';
    elseif ~accept.solver_success_all
        reason = 'solver_failure';
    elseif ~accept.errors_monotone_decreasing
        reason = 'primary_errors_not_monotone_decreasing';
    elseif ~accept.qbar_projection_count_zero
        reason = 'qbar_projection_count_nonzero';
    elseif ~accept.q_admissible
        reason = 'q_not_admissible';
    elseif ~accept.divergence_after_projection_small
        reason = 'divergence_after_projection_large';
    else
        reason = 'primary_L2_order_below_acceptance_bound';
    end
end

function value = last_valid(x)
    value = NaN;
    idx = find(isfinite(x), 1, 'last');
    if ~isempty(idx)
        value = x(idx);
    end
end

function value = numeric_field(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && isnumeric(s.(name)) && ~isempty(s.(name))
        value = s.(name);
    end
end

function value = logical_field(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = logical(s.(name));
    end
end

function value = numeric_field_nested(s, names, fallback)
    value = fallback;
    cur = s;
    for k = 1:numel(names)
        if ~isstruct(cur) || ~isfield(cur, names{k})
            return;
        end
        cur = cur.(names{k});
    end
    if isnumeric(cur) && ~isempty(cur)
        value = cur;
    end
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end
