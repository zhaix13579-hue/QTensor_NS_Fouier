function diag = BE2_l2_verification_with_closure_diagnostics(opts)
%BE2_L2_VERIFICATION_WITH_CLOSURE_DIAGNOSTICS Add closure diagnostics only.
%   This helper does not change the L2 pass/fail logic.  It runs the existing
%   Round 34 L2 report and appends independent closure BFGS diagnostics.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    report = BE2_complete_scheme_full_parameter_startup_L2_experiment(opts);
    l2_summary = BE2_l2_verification_report_summary(report);
    closure_summary = BE2_closure_solver_performance_audit(opts);
    diag = struct();
    diag.l2_summary = l2_summary;
    diag.closure = closure_summary;
    diag.primary_L2_pass_unchanged = true;
    diag.pressure_diagnostic_only_unchanged = true;
end
