function diag = test_BE2_test_coverage_summary()
%TEST_BE2_TEST_COVERAGE_SUMMARY Checks test coverage categorization.
    root = fileparts(fileparts(mfilename('fullpath')));
    coverage = BE2_test_coverage_summary(root);

    required_categories = {'residual', 'jvp', 'solver', 'projection', ...
        'admissibility', 'quadrature', 'fourier', 'closure'};
    for k = 1:numel(required_categories)
        name = required_categories{k};
        if ~isfield(coverage.categories, name) || ...
                isempty(coverage.categories.(name))
            error('test_BE2_test_coverage_summary:MissingCategory', ...
                'coverage category %s is empty.', name);
        end
        if ~isfield(coverage.category_counts, name) || ...
                coverage.category_counts.(name) < 1
            error('test_BE2_test_coverage_summary:BadCount', ...
                'coverage category %s has no tests.', name);
        end
    end
    if coverage.num_tests < 91
        error('test_BE2_test_coverage_summary:TooFewTests', ...
            'expected at least 91 tests, found %d.', coverage.num_tests);
    end

    diag = struct();
    diag.num_tests = coverage.num_tests;
    diag.fourier_count = coverage.category_counts.fourier;
    diag.projection_count = coverage.category_counts.projection;
    diag.quadrature_count = coverage.category_counts.quadrature;
    diag.admissibility_count = coverage.category_counts.admissibility;
    diag.closure_count = coverage.category_counts.closure;
    diag.residual_count = coverage.category_counts.residual;
    diag.jvp_count = coverage.category_counts.jvp;
    diag.solver_count = coverage.category_counts.solver;
    diag.diagnostics_count = coverage.category_counts.diagnostics;
    diag.no_fd_audit_count = coverage.category_counts.no_fd_audit;
end
