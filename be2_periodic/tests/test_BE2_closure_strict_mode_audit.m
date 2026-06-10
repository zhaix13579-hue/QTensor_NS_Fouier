function diag = test_BE2_closure_strict_mode_audit()
%TEST_BE2_CLOSURE_STRICT_MODE_AUDIT Verify strict mode is diagnostic-only.
    audit = BE2_closure_strict_mode_audit(struct());
    if audit.production_default_mode ~= "production" || audit.strict_mode ~= "strict_test"
        error('test_BE2_closure_strict_mode_audit:BadModes', ...
            'closure modes are not separated.');
    end
    if ~audit.production_success
        error('test_BE2_closure_strict_mode_audit:SolveFailed', ...
            'production closure solve failed.');
    end
    if ~audit.strict_test_only
        error('test_BE2_closure_strict_mode_audit:StrictNotIsolated', ...
            'strict mode must be test-only and not production default.');
    end
    if ~audit.strict_improves_or_matches
        error('test_BE2_closure_strict_mode_audit:StrictWorse', ...
            'strict mode gradient %.16e worse than production %.16e.', ...
            audit.strict_grad_norm, audit.production_grad_norm);
    end

    diag = struct();
    diag.production_tol = audit.production_tol;
    diag.strict_tol = audit.strict_tol;
    diag.production_grad_norm = audit.production_grad_norm;
    diag.strict_grad_norm = audit.strict_grad_norm;
    diag.production_iter = audit.production_iter;
    diag.strict_iter = audit.strict_iter;
    diag.strict_success = audit.strict_success;
    diag.strict_status = audit.strict_status;
end
