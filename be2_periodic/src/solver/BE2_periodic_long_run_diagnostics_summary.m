function diag = BE2_periodic_long_run_diagnostics_summary(result_or_suite, opts)
%BE2_PERIODIC_LONG_RUN_DIAGNOSTICS_SUMMARY Summarize long-run histories.
    if nargin < 1 || isempty(result_or_suite)
        result_or_suite = struct();
    end
    if nargin < 2 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    history = extract_history(result_or_suite);
    diag = struct();
    diag.steps = values_from_history(history, 'step', false);
    diag.times = values_from_history(history, 'time', false);
    diag.q_margin_min_series = values_from_history(history, ...
        'q_margin_min', true);
    diag.div_after_projection_series = values_from_history(history, ...
        'div_after_projection', true);
    diag.newton_iterations_series = values_from_history(history, ...
        'newton_iterations', true);
    diag.gmres_iterations_series = values_from_history(history, ...
        'gmres_iterations', true);
    diag.closure_iter_series = values_from_history(history, ...
        'closure_max_iter', true);
    diag.closure_grad_norm_series = values_from_history(history, ...
        'closure_max_grad_norm', true);
    diag.residual_reduction_ratio_series = values_from_history(history, ...
        'residual_reduction_ratio', true);
    diag.min_q_margin = min_finite(diag.q_margin_min_series);
    diag.max_div_after_projection = max_finite(diag.div_after_projection_series);
    diag.max_newton_iterations = max_finite(diag.newton_iterations_series);
    diag.max_gmres_iterations = max_finite(diag.gmres_iterations_series);
    diag.max_closure_iter = max_finite(diag.closure_iter_series);
    diag.max_closure_grad_norm = max_finite(diag.closure_grad_norm_series);
    diag.closure_failure_count = sum_finite(values_from_history(history, ...
        'closure_failure_count', true));
    diag.closure_reset_count = sum_finite(values_from_history(history, ...
        'closure_reset_count', true));
    diag.closure_line_search_failure_count = ...
        sum_finite(values_from_history(history, ...
        'closure_line_search_failure_count', true));
    diag.newton_failure_count = count_newton_failures(history);
    diag.monotone_time = isempty(diag.times) || all(diff(diag.times) >= -eps);
    diag.all_finite = all_finite(diag.steps) && all_finite(diag.times) && ...
        all_finite(diag.q_margin_min_series) && ...
        all_finite(diag.div_after_projection_series) && ...
        all_finite(diag.newton_iterations_series) && ...
        all_finite(diag.gmres_iterations_series) && ...
        all_finite(diag.closure_iter_series) && ...
        all_finite(diag.closure_grad_norm_series) && ...
        all_finite(diag.residual_reduction_ratio_series);
    diag.pressure_diagnostic_only = true;
end

function history = extract_history(s)
    if isstruct(s) && isfield(s, 'history')
        history = s.history;
    elseif isstruct(s) && isfield(s, 'result') && isfield(s.result, 'history')
        history = s.result.history;
    else
        history = repmat(struct(), 0, 1);
    end
end

function values = values_from_history(history, name, finite_only)
    if isempty(history) || ~isstruct(history) || ~isfield(history, name)
        values = [];
        return;
    end
    values = [history.(name)];
    if finite_only
        values = values(isfinite(values));
    end
end

function count = count_newton_failures(history)
    count = 0;
    if isempty(history) || ~isstruct(history) || ~isfield(history, 'reason')
        return;
    end
    reasons = string({history.reason});
    count = sum(startsWith(reasons, "newton_failure"));
end

function tf = all_finite(x)
    tf = isempty(x) || all(isfinite(x));
end

function value = max_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = NaN; else, value = max(x); end
end

function value = min_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = NaN; else, value = min(x); end
end

function value = sum_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = 0; else, value = sum(x); end
end
