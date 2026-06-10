function summary = BE2_residual_monitor_summary(mon)
%BE2_RESIDUAL_MONITOR_SUMMARY Summarize residual-monitor history.
    if nargin < 1 || isempty(mon)
        mon = BE2_residual_monitor_init();
    end

    finite_res = mon.residual_norms(isfinite(mon.residual_norms));
    summary = struct();
    summary.num_records = numel(mon.residual_norms);
    summary.iterations = mon.iterations;
    summary.converged = logical(mon.converged);
    summary.reason = mon.reason;
    summary.has_nonfinite_residual = any(logical(mon.nonfinite_residual_history));

    if isempty(mon.residual_norms)
        summary.initial_residual_norm = NaN;
        summary.final_residual_norm = NaN;
        summary.min_residual_norm = NaN;
        summary.min_residual_iteration = NaN;
        summary.residual_reduction_ratio = NaN;
        summary.all_finite = true;
        return;
    end

    summary.initial_residual_norm = mon.residual_norms(1);
    summary.final_residual_norm = mon.residual_norms(end);
    summary.all_finite = all(isfinite(mon.residual_norms));
    if isempty(finite_res)
        summary.min_residual_norm = NaN;
        summary.min_residual_iteration = NaN;
    else
        [summary.min_residual_norm, local_idx] = min(mon.residual_norms);
        if isfinite(summary.min_residual_norm)
            summary.min_residual_iteration = mon.iterations(local_idx);
        else
            [summary.min_residual_norm, finite_idx] = min(finite_res);
            finite_positions = find(isfinite(mon.residual_norms));
            summary.min_residual_iteration = mon.iterations(finite_positions(finite_idx));
        end
    end

    if isfinite(summary.initial_residual_norm) && summary.initial_residual_norm > 0
        summary.residual_reduction_ratio = summary.final_residual_norm / summary.initial_residual_norm;
    else
        summary.residual_reduction_ratio = NaN;
    end
end
