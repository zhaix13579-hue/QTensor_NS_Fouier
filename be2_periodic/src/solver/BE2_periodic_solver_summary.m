function summary = BE2_periodic_solver_summary(history)
%BE2_PERIODIC_SOLVER_SUMMARY Summarize production-candidate run diagnostics.
    if isempty(history)
        summary = empty_summary();
        return;
    end
    summary = struct();
    summary.history_length = numel(history);
    summary.max_residual_reduction_ratio = max_finite([history.residual_reduction_ratio]);
    summary.max_div_after_projection = max_finite([history.div_after_projection]);
    summary.min_q_margin = min_finite([history.q_margin_min]);
    summary.max_closure_iter = max_finite([history.closure_max_iter]);
    summary.max_closure_grad_norm = max_finite([history.closure_max_grad_norm]);
    summary.closure_failure_count = sum_finite([history.closure_failure_count]);
    summary.closure_reset_count = sum_finite([history.closure_reset_count]);
    summary.closure_line_search_failure_count = ...
        sum_finite([history.closure_line_search_failure_count]);
    summary.failed_step_count = sum(~[history.success]);
    summary.final_time = history(end).time;
    summary.final_step = history(end).step;
end

function summary = empty_summary()
    summary = struct('history_length', 0, ...
        'max_residual_reduction_ratio', NaN, ...
        'max_div_after_projection', NaN, 'min_q_margin', NaN, ...
        'max_closure_iter', NaN, 'max_closure_grad_norm', NaN, ...
        'closure_failure_count', 0, 'closure_reset_count', 0, ...
        'closure_line_search_failure_count', 0, 'failed_step_count', 0, ...
        'final_time', NaN, 'final_step', NaN);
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
