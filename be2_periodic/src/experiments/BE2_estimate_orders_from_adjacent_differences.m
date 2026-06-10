function orders = BE2_estimate_orders_from_adjacent_differences(diffs, ntime_list, opts)
%BE2_ESTIMATE_ORDERS_FROM_ADJACENT_DIFFERENCES Estimate Cauchy orders.
    if nargin < 2 || isempty(ntime_list)
        ntime_list = infer_ntime_list(diffs);
    end
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    metrics = metric_names();
    ndiff = numel(diffs.q_l2);
    norder = max(0, ndiff - 1);
    floor_value = get_option(opts, 'ntime_order_roundoff_floor', 1.0e-14);
    monotone_tol = get_option(opts, 'ntime_order_monotone_tol', 1.0e-12);

    orders = struct();
    for k = 1:numel(metrics)
        orders.(metrics{k}) = NaN(1, norder);
    end
    orders.valid = struct();
    for k = 1:numel(metrics)
        orders.valid.(metrics{k}) = false(1, norder);
    end
    orders.valid_all = false(1, norder);
    orders.warnings = {};
    orders.ntime = ntime_list(1:max(0, numel(ntime_list) - 2));
    orders.ntime_coarse = orders.ntime;
    orders.ntime_fine = ntime_list(2:max(1, numel(ntime_list) - 1));

    for j = 1:numel(metrics)
        name = metrics{j};
        values = diffs.(name);
        for k = 1:norder
            coarse = values(k);
            fine = values(k + 1);
            [value, valid, warning] = estimate_one(coarse, fine, floor_value, monotone_tol);
            orders.(name)(k) = value;
            orders.valid.(name)(k) = valid;
            if ~isempty(warning)
                orders.warnings{end + 1} = sprintf('%s[%d]: %s', name, k, warning); %#ok<AGROW>
            end
        end
    end

    for k = 1:norder
        orders.valid_all(k) = orders.valid.q_l2(k) && orders.valid.v_l2(k) && ...
            orders.valid.vtilde_l2(k) && orders.valid.combined_qv_l2(k);
    end
end

function [order, valid, warning] = estimate_one(coarse, fine, floor_value, monotone_tol)
    order = NaN;
    valid = false;
    warning = '';
    if ~isfinite(coarse) || ~isfinite(fine) || coarse <= 0 || fine <= 0
        warning = 'zero or nonfinite adjacent difference';
        return;
    end
    if min(coarse, fine) < floor_value
        warning = 'adjacent difference near roundoff floor';
        return;
    end
    if fine > coarse * (1 + monotone_tol)
        warning = 'nonmonotone adjacent differences';
        return;
    end
    order = log2(coarse / fine);
    valid = isfinite(order);
end

function ntime_list = infer_ntime_list(diffs)
    ntime_list = [diffs.ntime, diffs.ntime_fine(end)];
end

function fields = metric_names()
    fields = {'q_l2', 'v_l2', 'vtilde_l2', 'combined_qv_l2', ...
        'p_zero_mean_l2', 'gradp_l2'};
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end
