function diag = test_BE2_closure_pointwise_compare_audit()
%TEST_BE2_CLOSURE_POINTWISE_COMPARE_AUDIT Verify MATLAB closure comparison.
    audit = BE2_closure_pointwise_compare_audit(struct());
    if audit.case_count ~= 5
        error('test_BE2_closure_pointwise_compare_audit:BadCaseCount', ...
            'expected five deterministic q cases.');
    end
    if ~audit.smoke_pass
        error('test_BE2_closure_pointwise_compare_audit:SmokeFailed', ...
            'closure block rel_l2 %.16e exceeds %.16e.', ...
            audit.max_closure_block_rel_l2, audit.smoke_tol);
    end
    fields = {'rel_a', 'rel_M', 'rel_M_inv', 'rel_m4P', 'rel_Q4', ...
        'objective_values', 'final_grad_norms', 'iter_counts'};
    for k = 1:numel(fields)
        value = audit.(fields{k});
        if any(~isfinite(value(:)))
            error('test_BE2_closure_pointwise_compare_audit:NonFinite', ...
                '%s contains NaN/Inf.', fields{k});
        end
    end
    if audit.max_final_grad_norm > 1.0e-6
        error('test_BE2_closure_pointwise_compare_audit:BadGradNorm', ...
            'max final gradient %.16e too large.', audit.max_final_grad_norm);
    end

    diag = struct();
    diag.case_count = audit.case_count;
    diag.max_closure_block_rel_l2 = audit.max_closure_block_rel_l2;
    diag.smoke_pass = audit.smoke_pass;
    diag.strict_pass = audit.strict_pass;
    diag.max_final_grad_norm = audit.max_final_grad_norm;
    diag.max_iter = audit.max_iter;
end
