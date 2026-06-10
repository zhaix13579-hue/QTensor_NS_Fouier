function diag = test_BE2_project_status_summary()
%TEST_BE2_PROJECT_STATUS_SUMMARY Checks high-level project status helper.
    root = fileparts(fileparts(mfilename('fullpath')));
    status = BE2_collect_project_status(root);

    required = {'num_tests', 'has_residual_fixtures', 'has_jvp_fixtures', ...
        'has_newton_smoke_stepper', 'has_production_stepper', ...
        'has_trajectory_runner', 'has_dirichlet_second_order', ...
        'no_fd_audit_passed', 'no_legacy_modification_claim', ...
        'module_maturity_summary', 'boundary_audit_passed'};
    for k = 1:numel(required)
        if ~isfield(status, required{k})
            error('test_BE2_project_status_summary:MissingField', ...
                'status missing field %s.', required{k});
        end
    end

    if status.num_tests < 91
        error('test_BE2_project_status_summary:TooFewTests', ...
            'expected at least 91 tests, found %d.', status.num_tests);
    end
    if ~status.has_residual_fixtures || ~status.has_jvp_fixtures
        error('test_BE2_project_status_summary:MissingFixtures', ...
            'residual and JVP fixtures should be present.');
    end
    if ~status.has_newton_smoke_stepper
        error('test_BE2_project_status_summary:MissingSmokeStepper', ...
            'Newton smoke stepper should be present.');
    end
    if status.has_production_stepper || status.has_trajectory_runner || ...
            status.has_dirichlet_second_order
        error('test_BE2_project_status_summary:ForbiddenCapability', ...
            'production stepper, trajectory runner, or Dirichlet/LGL path should not exist.');
    end
    if ~status.no_fd_audit_passed || ~status.no_legacy_modification_claim || ...
            ~status.boundary_audit_passed
        error('test_BE2_project_status_summary:AuditFailed', ...
            'project status audits should pass.');
    end

    maturity = status.module_maturity_summary;
    if maturity.level1_count < 4 || maturity.level2_count < 3 || ...
            maturity.level3_count < 6 || maturity.level4_count ~= 0
        error('test_BE2_project_status_summary:BadMaturitySummary', ...
            'module maturity summary does not match Round 18 expectations.');
    end

    diag = struct();
    diag.num_tests = status.num_tests;
    diag.has_residual_fixtures = status.has_residual_fixtures;
    diag.has_jvp_fixtures = status.has_jvp_fixtures;
    diag.has_newton_smoke_stepper = status.has_newton_smoke_stepper;
    diag.has_production_stepper = status.has_production_stepper;
    diag.has_trajectory_runner = status.has_trajectory_runner;
    diag.has_dirichlet_second_order = status.has_dirichlet_second_order;
    diag.no_fd_audit_passed = status.no_fd_audit_passed;
    diag.no_legacy_modification_claim = status.no_legacy_modification_claim;
    diag.level1_count = maturity.level1_count;
    diag.level2_count = maturity.level2_count;
    diag.level3_count = maturity.level3_count;
    diag.level4_count = maturity.level4_count;
end
