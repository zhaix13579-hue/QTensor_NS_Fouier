function diag = test_BE2_smoke_production_boundary_audit()
%TEST_BE2_SMOKE_PRODUCTION_BOUNDARY_AUDIT Checks smoke/production guardrails.
    root = fileparts(fileparts(mfilename('fullpath')));
    audit = BE2_check_smoke_production_boundary(root);

    if ~audit.all_smoke_functions_present || ~audit.all_smoke_functions_named || ...
            ~audit.all_smoke_functions_marked
        error('test_BE2_smoke_production_boundary_audit:SmokeBoundaryFailed', ...
            'all smoke functions must exist, be named smoke, and be marked smoke.');
    end
    if audit.has_production_stepper || audit.has_production_solver || ...
            audit.has_trajectory_runner
        error('test_BE2_smoke_production_boundary_audit:ProductionFileFound', ...
            'production solver/stepper/runner file should not exist.');
    end
    if audit.has_forbidden_matvec
        error('test_BE2_smoke_production_boundary_audit:ForbiddenMatvec', ...
            'forbidden production matvec pattern found: %s', ...
            strjoin(audit.forbidden_matvec_hits, '; '));
    end
    if audit.has_dirichlet_second_order || audit.calls_legendre_lgl_derivatives
        error('test_BE2_smoke_production_boundary_audit:DirichletOrLGL', ...
            'Dirichlet/LGL second-order path should not exist.');
    end
    if ~audit.passed
        error('test_BE2_smoke_production_boundary_audit:AuditFailed', ...
            'boundary audit did not pass.');
    end

    diag = struct();
    diag.smoke_function_count = numel(audit.smoke_functions);
    diag.all_smoke_functions_present = audit.all_smoke_functions_present;
    diag.all_smoke_functions_named = audit.all_smoke_functions_named;
    diag.all_smoke_functions_marked = audit.all_smoke_functions_marked;
    diag.production_stepper_file_count = numel(audit.production_stepper_files);
    diag.production_solver_file_count = numel(audit.production_solver_files);
    diag.trajectory_runner_file_count = numel(audit.trajectory_runner_files);
    diag.dirichlet_second_order_file_count = numel(audit.dirichlet_second_order_files);
    diag.forbidden_matvec_hit_count = numel(audit.forbidden_matvec_hits);
    diag.legendre_derivative_hit_count = numel(audit.legendre_derivative_hits);
end
