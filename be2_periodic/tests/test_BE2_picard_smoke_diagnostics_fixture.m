function diag = test_BE2_picard_smoke_diagnostics_fixture()
%TEST_BE2_PICARD_SMOKE_DIAGNOSTICS_FIXTURE Regression for Picard smoke diagnostics.
    fixture_path = fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_picard_smoke_diagnostics_case_v1.mat');
    before = dir(fixture_path);
    s = load(fixture_path, 'case_data');
    expected = s.case_data;
    actual = BE2_make_solver_diagnostic_case('picard_smoke_v1', struct());
    after = dir(fixture_path);

    assert_below(abs(before.datenum - after.datenum), 0, 'fixture timestamp mutation');
    fields = {'initial_residual_norm', 'final_residual_norm', 'residual_reduction_ratio', ...
        'iterations', 'converged', 'min_alpha', 'q_min_lambda_final', 'q_max_lambda_final', ...
        'div_before_projection', 'div_after_projection', 'div_reduction_ratio', 'pressure_mean'};
    max_error = 0;
    for k = 1:numel(fields)
        max_error = max(max_error, abs(double(actual.(fields{k})) - double(expected.(fields{k}))));
    end
    assert_below(max_error, 1e-12, 'Picard diagnostic regression');
    if actual.residual_reduction_ratio >= 1
        error('test_BE2_picard_smoke_diagnostics_fixture:NoResidualDecrease', ...
            'Picard smoke residual reduction ratio must be < 1.');
    end
    if actual.q_min_lambda_final <= -1/3 || actual.q_max_lambda_final >= 2/3
        error('test_BE2_picard_smoke_diagnostics_fixture:InadmissibleQ', ...
            'final q diagnostics are inadmissible.');
    end
    if actual.div_reduction_ratio >= 1e-6
        error('test_BE2_picard_smoke_diagnostics_fixture:ProjectionFailed', ...
            'projection divergence ratio is too large.');
    end

    diag = struct();
    diag.max_diagnostic_error = max_error;
    diag.initial_residual_norm = actual.initial_residual_norm;
    diag.final_residual_norm = actual.final_residual_norm;
    diag.residual_reduction_ratio = actual.residual_reduction_ratio;
    diag.iterations = actual.iterations;
    diag.converged = actual.converged;
    diag.min_alpha = actual.min_alpha;
    diag.q_min_lambda_final = actual.q_min_lambda_final;
    diag.q_max_lambda_final = actual.q_max_lambda_final;
    diag.div_reduction_ratio = actual.div_reduction_ratio;
    diag.pressure_mean = actual.pressure_mean;
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_picard_smoke_diagnostics_fixture:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
