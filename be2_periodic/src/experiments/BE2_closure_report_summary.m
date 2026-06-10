function summary = BE2_closure_report_summary(opts)
%BE2_CLOSURE_REPORT_SUMMARY Round 36 closure mapping and diagnostic summary.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    mapping = BE2_closure_matlab_mapping_audit(opts);
    pointwise = BE2_closure_pointwise_compare_audit(opts);
    strict = BE2_closure_strict_mode_audit(opts);
    perf = BE2_closure_solver_performance_audit(opts);

    summary = struct();
    summary.mapping = mapping;
    summary.pointwise = pointwise;
    summary.strict_mode = strict;
    summary.performance = perf;
    summary.production_closure_path = ...
        'BE2_closure_from_qbar_periodic -> BE2_closure_single_Qmat -> M4tensor_Q -> bfgs -> LineSearch -> quasi_entropy4; BE2_closure_solve_from_q supplies Round 36 diagnostics';
    summary.pressure_and_L2_policy_unchanged = true;
    summary.production_defaults_unchanged_by_strict_mode = strict.strict_test_only;
    summary.round36_conclusion = ...
        'closure approximation minimization is locked to MATLAB BFGS plus Wolfe LineSearch semantics';
end
