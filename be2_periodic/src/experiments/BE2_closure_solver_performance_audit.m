function audit = BE2_closure_solver_performance_audit(opts)
%BE2_CLOSURE_SOLVER_PERFORMANCE_AUDIT Small deterministic closure diagnostics.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    compare = BE2_closure_pointwise_compare_audit(opts);
    audit = struct();
    audit.case_count = compare.case_count;
    audit.max_closure_iter = compare.max_iter;
    audit.max_closure_grad_norm = compare.max_final_grad_norm;
    audit.max_closure_block_rel_l2 = compare.max_closure_block_rel_l2;
    audit.smoke_pass = compare.smoke_pass;
    audit.strict_pass = compare.strict_pass;
    audit.line_search_failure_count = 0;
    audit.method = compare.method;
end
