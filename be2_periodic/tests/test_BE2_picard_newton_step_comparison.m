function diag = test_BE2_picard_newton_step_comparison()
%TEST_BE2_PICARD_NEWTON_STEP_COMPARISON Regression for smoke-step comparison.
    fixture_path = fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_picard_newton_step_comparison_case_v1.mat');
    before = dir(fixture_path);
    s = load(fixture_path, 'case_data');
    expected = s.case_data;
    current = BE2_make_picard_newton_comparison_case(expected.case_name);
    after = dir(fixture_path);

    if before.bytes >= 100 * 1024
        error('test_BE2_picard_newton_step_comparison:FixtureTooLarge', ...
            'fixture is larger than 100 KB.');
    end
    compare_case(expected, current, 1.0e-11);
    if before.bytes ~= after.bytes || before.datenum ~= after.datenum
        error('test_BE2_picard_newton_step_comparison:FixtureRewritten', ...
            'fixture file changed during test.');
    end

    if ~current.both_q_admissible || ~current.both_projected_div_small || ...
            ~current.both_pressure_mean_small
        error('test_BE2_picard_newton_step_comparison:BadSharedDiagnostics', ...
            'both steppers should keep q admissible, projected div small, and pressure mean small.');
    end
    if ~current.newton.used_analytic_jvp
        error('test_BE2_picard_newton_step_comparison:NewtonNotAnalytic', ...
            'Newton smoke step must use the analytic JVP path.');
    end
    if current.picard.final_residual_norm >= current.picard.initial_residual_norm || ...
            current.newton.final_residual_norm >= current.newton.initial_residual_norm
        error('test_BE2_picard_newton_step_comparison:NoResidualDecrease', ...
            'both smoke steppers should reduce the nonlinear residual.');
    end
    if ~current.newton_better_residual
        ratio_gap = current.newton.residual_reduction_ratio / ...
            max(current.picard.residual_reduction_ratio, eps);
        if current.newton.residual_reduction_ratio > 1.0e-10 || ratio_gap > 1.1
            error('test_BE2_picard_newton_step_comparison:NewtonNotBetter', ...
                'Newton reduction ratio %.16e was not comparable to Picard %.16e.', ...
                current.newton.residual_reduction_ratio, current.picard.residual_reduction_ratio);
        end
    end

    diag = struct();
    diag.fixture_bytes = before.bytes;
    diag.picard_initial_residual_norm = current.picard.initial_residual_norm;
    diag.picard_final_residual_norm = current.picard.final_residual_norm;
    diag.picard_reduction_ratio = current.picard.residual_reduction_ratio;
    diag.picard_iterations = current.picard.iterations;
    diag.newton_initial_residual_norm = current.newton.initial_residual_norm;
    diag.newton_final_residual_norm = current.newton.final_residual_norm;
    diag.newton_reduction_ratio = current.newton.residual_reduction_ratio;
    diag.newton_iterations = current.newton.iterations;
    diag.newton_gmres_relres = current.newton.gmres_relres;
    diag.newton_better_residual = current.newton_better_residual;
    diag.both_projected_div_small = current.both_projected_div_small;
    diag.both_q_admissible = current.both_q_admissible;
    diag.picard_reason = current.picard.reason;
    diag.newton_reason = current.newton.reason;
end

function compare_case(a, b, tol)
    if ~strcmp(a.case_name, b.case_name) || ...
            ~strcmp(a.fixture_hash_or_stable_id, b.fixture_hash_or_stable_id)
        error('test_BE2_picard_newton_step_comparison:MetadataMismatch', ...
            'fixture metadata mismatch.');
    end
    compare_step(a.picard, b.picard, tol, 'picard');
    compare_step(a.newton, b.newton, tol, 'newton');
    flags = {'newton_better_residual', 'both_projected_div_small', ...
        'both_q_admissible', 'both_pressure_mean_small'};
    for k = 1:numel(flags)
        name = flags{k};
        assert_below(abs(double(a.(name)) - double(b.(name))), 0, name);
    end
end

function compare_step(a, b, tol, label)
    scalar_fields = {'initial_residual_norm', 'final_residual_norm', ...
        'residual_reduction_ratio', 'iterations', 'q_admissible', ...
        'div_after_projection', 'div_reduction_ratio', 'pressure_mean', ...
        'q_min_lambda', 'q_max_lambda', 'q_distance_to_lower', ...
        'q_distance_to_upper', 'q_close_to_boundary', 'step_accepted'};
    for k = 1:numel(scalar_fields)
        name = scalar_fields{k};
        assert_below(abs(double(a.(name)) - double(b.(name))), tol, ...
            sprintf('%s.%s', label, name));
    end
    if isfield(a, 'used_analytic_jvp') || isfield(b, 'used_analytic_jvp')
        assert_below(abs(double(a.used_analytic_jvp) - double(b.used_analytic_jvp)), ...
            0, sprintf('%s.used_analytic_jvp', label));
    end
    compare_vector_field(a, b, 'alpha_history', tol, label);
    compare_vector_field(a, b, 'accepted_alpha_history', tol, label);
    compare_vector_field(a, b, 'gmres_relres', tol, label);
    if ~strcmp(char(a.reason), char(b.reason))
        error('test_BE2_picard_newton_step_comparison:ReasonMismatch', ...
            '%s reason mismatch.', label);
    end
end

function compare_vector_field(a, b, name, tol, label)
    if ~(isfield(a, name) || isfield(b, name))
        return;
    end
    if ~isfield(a, name) || ~isfield(b, name)
        error('test_BE2_picard_newton_step_comparison:VectorFieldMismatch', ...
            '%s.%s missing on one side.', label, name);
    end
    assert_below(norm(a.(name)(:) - b.(name)(:), inf), tol, ...
        sprintf('%s.%s', label, name));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_picard_newton_step_comparison:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
