function diag = test_BE2_newton_smoke_diagnostics_fixture()
%TEST_BE2_NEWTON_SMOKE_DIAGNOSTICS_FIXTURE Smooth Newton smoke fixture.
    fixture_path = fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_newton_smoke_diagnostics_case_v1.mat');
    before = dir(fixture_path);
    s = load(fixture_path, 'case_data');
    expected = s.case_data;
    current = BE2_make_newton_smoke_diagnostic_case(expected.case_name);
    after = dir(fixture_path);

    compare_case(expected, current, 1.0e-12);
    if ~current.used_analytic_jvp
        error('test_BE2_newton_smoke_diagnostics_fixture:NotAnalyticJVP', ...
            'fixture case must report analytic JVP usage.');
    end
    if current.residual_reduction_ratio >= 1.0e-6
        error('test_BE2_newton_smoke_diagnostics_fixture:WeakReduction', ...
            'smooth Newton smoke reduction ratio is too large.');
    end
    if before.bytes ~= after.bytes || before.datenum ~= after.datenum
        error('test_BE2_newton_smoke_diagnostics_fixture:FixtureRewritten', ...
            'fixture file changed during test.');
    end

    diag = struct();
    diag.fixture_bytes = before.bytes;
    diag.initial_residual_norm = current.initial_residual_norm;
    diag.final_residual_norm = current.final_residual_norm;
    diag.residual_reduction_ratio = current.residual_reduction_ratio;
    diag.iterations = current.iterations;
    diag.converged = current.converged;
    diag.gmres_relres = current.gmres_relres;
    diag.q_min_distance_to_lower_final = current.q_min_distance_to_lower_history(end);
    diag.q_min_distance_to_upper_final = current.q_min_distance_to_upper_history(end);
end

function compare_case(a, b, tol)
    scalar_fields = {'initial_residual_norm', 'final_residual_norm', ...
        'residual_reduction_ratio', 'iterations', 'converged', 'used_analytic_jvp'};
    vector_fields = {'residual_norms', 'alpha_history', 'gmres_flags', ...
        'gmres_relres', 'gmres_iters', 'q_min_lambda_history', ...
        'q_max_lambda_history', 'q_min_distance_to_lower_history', ...
        'q_min_distance_to_upper_history', 'q_num_violations_history'};
    for k = 1:numel(scalar_fields)
        name = scalar_fields{k};
        assert_below(abs(double(a.(name)) - double(b.(name))), tol, name);
    end
    for k = 1:numel(vector_fields)
        name = vector_fields{k};
        assert_below(norm(a.(name)(:) - b.(name)(:), inf), tol, name);
    end
    if ~strcmp(a.case_name, b.case_name) || ~strcmp(a.reason, b.reason) || ...
            ~strcmp(a.fixture_hash_or_stable_id, b.fixture_hash_or_stable_id)
        error('test_BE2_newton_smoke_diagnostics_fixture:MetadataMismatch', ...
            'fixture metadata mismatch.');
    end
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_newton_smoke_diagnostics_fixture:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
