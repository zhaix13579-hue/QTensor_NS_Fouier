function diag = test_BE2_closure_block_apply_equivalence()
%TEST_BE2_CLOSURE_BLOCK_APPLY_EQUIVALENCE Round 53 tiny sparse audit.
    audit = BE2_closure_block_apply_equivalence_audit(struct('Nx', 4, 'Ny', 4));
    if ~audit.success || audit.max_rel_error > 1.0e-12 || ...
            audit.max_loop_rel_error > 1.0e-14 || ...
            audit.uses_global_sparse_production || ...
            audit.uses_finite_difference_jvp || ~audit.bad_shape_rejected
        error('test_BE2_closure_block_apply_equivalence:Failed', ...
            'Round 53 closure block pointwise equivalence failed.');
    end
    required = ["M", "M_inv", "m4P", "Q4"];
    if ~all(ismember(required, audit.available_names))
        error('test_BE2_closure_block_apply_equivalence:MissingObject', ...
            'not all required closure objects were available.');
    end
    diag = struct();
    diag.max_rel_error = audit.max_rel_error;
    diag.max_loop_rel_error = audit.max_loop_rel_error;
    diag.Q4_available = audit.Q4_available;
    diag.Q4_source = audit.Q4_source;
    diag.uses_global_sparse_production = audit.uses_global_sparse_production;
    diag.uses_finite_difference_jvp = audit.uses_finite_difference_jvp;
end
