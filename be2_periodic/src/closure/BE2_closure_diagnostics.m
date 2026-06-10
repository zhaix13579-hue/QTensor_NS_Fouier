function diag = BE2_closure_diagnostics(point_infos)
%BE2_CLOSURE_DIAGNOSTICS Aggregate pointwise closure BFGS diagnostics.
    if isempty(point_infos)
        diag = empty_diag();
        return;
    end
    n = numel(point_infos);
    iter = NaN(n, 1);
    grad = NaN(n, 1);
    reset = zeros(n, 1);
    line_fail = false(n, 1);
    invalid_dir = zeros(n, 1);
    success = false(n, 1);
    lower = NaN(n, 1);
    upper = NaN(n, 1);
    for k = 1:n
        info = point_infos{k};
        lower(k) = info.distance_to_lower;
        upper(k) = info.distance_to_upper;
        if isfield(info, 'bfgs')
            b = info.bfgs;
            iter(k) = b.iter;
            grad(k) = b.grad_norm_final;
            reset(k) = b.reset_count;
            line_fail(k) = b.line_search_failure;
            invalid_dir(k) = b.invalid_direction_count;
            success(k) = b.success;
        end
    end
    diag = struct();
    diag.num_points = n;
    diag.max_closure_iter = max_or_nan(iter);
    diag.max_closure_grad_norm = max_or_nan(grad);
    diag.closure_failure_count = sum(~success);
    diag.closure_reset_count = sum(reset);
    diag.closure_line_search_failure_count = sum(line_fail);
    diag.closure_invalid_direction_count = sum(invalid_dir);
    diag.min_distance_to_lower = min_or_nan(lower);
    diag.min_distance_to_upper = min_or_nan(upper);
end

function diag = empty_diag()
    diag = struct();
    diag.num_points = 0;
    diag.max_closure_iter = NaN;
    diag.max_closure_grad_norm = NaN;
    diag.closure_failure_count = 0;
    diag.closure_reset_count = 0;
    diag.closure_line_search_failure_count = 0;
    diag.closure_invalid_direction_count = 0;
    diag.min_distance_to_lower = NaN;
    diag.min_distance_to_upper = NaN;
end

function value = max_or_nan(x)
    x = x(isfinite(x));
    if isempty(x)
        value = NaN;
    else
        value = max(x);
    end
end

function value = min_or_nan(x)
    x = x(isfinite(x));
    if isempty(x)
        value = NaN;
    else
        value = min(x);
    end
end
