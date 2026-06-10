function diag = test_BE2_production_readiness_no_new_solver()
%TEST_BE2_PRODUCTION_READINESS_NO_NEW_SOLVER Round 18 readiness guardrail.
    root = fileparts(fileparts(mfilename('fullpath')));
    audit = BE2_check_smoke_production_boundary(root);

    if audit.has_production_solver || audit.has_production_stepper || ...
            audit.has_trajectory_runner
        error('test_BE2_production_readiness_no_new_solver:ForbiddenProductionFile', ...
            'new production solver, stepper, or trajectory runner detected.');
    end
    if audit.has_forbidden_matvec || audit.has_dirichlet_second_order || ...
            audit.calls_legendre_lgl_derivatives
        error('test_BE2_production_readiness_no_new_solver:ForbiddenPath', ...
            'forbidden matvec or Dirichlet/LGL path detected.');
    end

    expected_docs = {'PRODUCTION_READINESS_CHECKLIST.md', ...
        'MODULE_MATURITY_MAP.md', 'SMOKE_VS_PRODUCTION_BOUNDARY.md', ...
        'FUTURE_PRODUCTION_STEPPER_API_DRAFT.md', 'TEST_COVERAGE_MAP.md'};
    for k = 1:numel(expected_docs)
        if exist(fullfile(root, 'docs', expected_docs{k}), 'file') ~= 2
            error('test_BE2_production_readiness_no_new_solver:MissingDoc', ...
                'missing Round 18 doc %s.', expected_docs{k});
        end
    end

    reg_diag = test_BE2_residual_regression_fixture();
    jvp_diag = test_BE2_jvp_operator_matches_direct();
    if reg_diag.R_relative_error > 1.0e-14 || ...
            jvp_diag.jvp_relative_error > 1.0e-14
        error('test_BE2_production_readiness_no_new_solver:FormulaRegressionChanged', ...
            'residual fixture or direct JVP regression changed.');
    end

    diag = struct();
    diag.production_solver_file_count = numel(audit.production_solver_files);
    diag.production_stepper_file_count = numel(audit.production_stepper_files);
    diag.trajectory_runner_file_count = numel(audit.trajectory_runner_files);
    diag.forbidden_matvec_hit_count = numel(audit.forbidden_matvec_hits);
    diag.dirichlet_second_order_file_count = numel(audit.dirichlet_second_order_files);
    diag.legendre_derivative_hit_count = numel(audit.legendre_derivative_hits);
    diag.round18_doc_count = numel(expected_docs);
    diag.residual_regression_relative_error = reg_diag.R_relative_error;
    diag.operator_direct_jvp_error = jvp_diag.jvp_relative_error;
end
