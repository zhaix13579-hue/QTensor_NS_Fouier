function orders = BE2_estimate_temporal_order(errors, dt_list)
%BE2_ESTIMATE_TEMPORAL_ORDER Estimate observed order from paired errors.
    if nargin < 2 || isempty(dt_list)
        error('BE2_estimate_temporal_order:MissingDtList', 'dt_list is required.');
    end
    dt_list = dt_list(:).';
    if ~isstruct(errors)
        error('BE2_estimate_temporal_order:BadErrors', 'errors must be a struct.');
    end
    fields = fieldnames(errors);

    orders = struct();
    orders.warnings = {};
    for k = 1:numel(fields)
        name = fields{k};
        [value, warn] = estimate_one(errors, name, dt_list);
        orders.(name) = value;
        if ~isempty(warn)
            orders.warnings{end + 1, 1} = warn; %#ok<AGROW>
        end
    end
    orders.valid = isempty(orders.warnings);
end

function [order, warning] = estimate_one(errors, name, dt_list)
    order = NaN;
    warning = '';
    if ~isstruct(errors) || ~isfield(errors, name)
        warning = [name ':missing'];
        return;
    end
    e = errors.(name)(:).';
    if numel(e) < 2
        warning = [name ':too_few_errors'];
        return;
    end
    dt = dt_list(1:numel(e));
    e1 = e(1:end-1);
    e2 = e(2:end);
    dt1 = dt(1:end-1);
    dt2 = dt(2:end);
    good = isfinite(e1) & isfinite(e2) & isfinite(dt1) & isfinite(dt2) & ...
        e1 > 0 & e2 > 0 & dt1 > 0 & dt2 > 0 & dt1 ~= dt2;
    if ~all(good)
        warning = [name ':nonpositive_or_nonfinite'];
        return;
    end
    order = log(e1 ./ e2) ./ log(dt1 ./ dt2);
    if isscalar(order)
        order = order(1);
    end
end
