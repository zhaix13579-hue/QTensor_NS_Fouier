function diag = test_BE2_newton_step_summary_fixture()
%TEST_BE2_NEWTON_STEP_SUMMARY_FIXTURE Regression for Newton smoke step summary.
    fixture_path = fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_newton_step_summary_case_v1.mat');
    before = dir(fixture_path);
    s = load(fixture_path, 'case_data');
    expected = s.case_data;
    current = BE2_make_newton_step_summary_case(expected.case_name);
    after = dir(fixture_path);

    if before.bytes >= 100 * 1024
        error('test_BE2_newton_step_summary_fixture:FixtureTooLarge', ...
            'fixture is larger than 100 KB.');
    end
    compare_case(expected, current, 1.0e-12);
    if before.bytes ~= after.bytes || before.datenum ~= after.datenum
        error('test_BE2_newton_step_summary_fixture:FixtureRewritten', ...
            'fixture file changed during test.');
    end
    if ~current.q_admissible || ~current.used_analytic_jvp || ~current.state_shift_ok
        error('test_BE2_newton_step_summary_fixture:BadFlags', ...
            'fixture should report admissible q, analytic JVP, and valid state shift.');
    end
    if current.div_reduction_ratio >= 1.0e-6 || abs(current.pressure_mean) > 1.0e-10
        error('test_BE2_newton_step_summary_fixture:BadProjection', ...
            'projection diagnostics are outside smoke thresholds.');
    end

    diag = struct();
    diag.fixture_bytes = before.bytes;
    diag.initial_residual_norm = current.initial_residual_norm;
    diag.final_residual_norm = current.final_residual_norm;
    diag.residual_reduction_ratio = current.residual_reduction_ratio;
    diag.newton_iterations = current.newton_iterations;
    diag.gmres_relres = current.gmres_relres;
    diag.div_reduction_ratio = current.div_reduction_ratio;
    diag.pressure_mean = current.pressure_mean;
    diag.q_distance_to_lower = current.q_distance_to_lower;
    diag.state_shift_ok = current.state_shift_ok;
end

function compare_case(a, b, tol)
    scalar_fields = {'initial_residual_norm', 'final_residual_norm', ...
        'residual_reduction_ratio', 'newton_iterations', 'used_analytic_jvp', ...
        'div_before_projection', 'div_after_projection', 'div_reduction_ratio', ...
        'pressure_mean', 'q_min_lambda', 'q_max_lambda', 'q_distance_to_lower', ...
        'q_distance_to_upper', 'q_admissible', 'q_close_to_boundary', 'state_shift_ok'};
    vector_fields = {'accepted_alpha_history', 'gmres_relres'};
    for k = 1:numel(scalar_fields)
        name = scalar_fields{k};
        assert_below(abs(double(a.(name)) - double(b.(name))), tol, name);
    end
    for k = 1:numel(vector_fields)
        name = vector_fields{k};
        assert_below(norm(a.(name)(:) - b.(name)(:), inf), tol, name);
    end
    if ~strcmp(a.case_name, b.case_name) || ...
            ~strcmp(a.fixture_hash_or_stable_id, b.fixture_hash_or_stable_id)
        error('test_BE2_newton_step_summary_fixture:MetadataMismatch', ...
            'fixture metadata mismatch.');
    end
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_newton_step_summary_fixture:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
