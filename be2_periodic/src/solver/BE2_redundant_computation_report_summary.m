function summary = BE2_redundant_computation_report_summary(raudit, opts)
%BE2_REDUNDANT_COMPUTATION_REPORT_SUMMARY Summarize Round 48 cache audit.
    if nargin < 1 || isempty(raudit)
        raudit = BE2_redundant_computation_audit(struct());
    end
    if nargin < 2 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    rec = string(raudit.recommendation);
    summary = struct();
    summary.item_count = numel(raudit.items);
    summary.cache_now_safe_count = sum(rec == "cache_now_safe");
    summary.step_local_count = sum(rec == "precompute_step_local");
    summary.newton_local_count = sum(rec == "precompute_newton_local");
    summary.shape_buffer_count = sum(rec == "use_shape_buffer_only");
    summary.highest_priority = ["step-local closure block cache", ...
        "Newton-local JVP pointwise coefficient cache", ...
        "global spectral multiplier cache", ...
        "GMRES shape-only temporary buffers"];
    summary.conclusion = "memory_for_time_candidates_identified";
    summary.pressure_diagnostic_only = true;
    summary.production_validated = false;
end
