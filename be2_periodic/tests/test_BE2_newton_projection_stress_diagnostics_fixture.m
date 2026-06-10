function diag = test_BE2_newton_projection_stress_diagnostics_fixture()
%TEST_BE2_NEWTON_PROJECTION_STRESS_DIAGNOSTICS_FIXTURE Stress fixture checks.
    fixture_path = fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_newton_projection_stress_diagnostics_case_v1.mat');
    before = dir(fixture_path);
    s = load(fixture_path, 'case_data');
    expected = s.case_data;
    current = BE2_make_newton_smoke_diagnostic_case(expected.case_name);
    after = dir(fixture_path);

    compare_case(expected, current, 1.0e-11);
    if any(diff(current.residual_norms) > 1.0e-10)
        error('test_BE2_newton_projection_stress_diagnostics_fixture:NonMonotone', ...
            'projection-stress residual norms should be monotone.');
    end
    if any(current.q_num_violations_history ~= 0)
        error('test_BE2_newton_projection_stress_diagnostics_fixture:InadmissibleQ', ...
            'projection-stress smoke q history should be admissible.');
    end
    if current.q_min_distance_to_lower_history(end) >= current.opts_relevant.q_boundary_warning_margin
        error('test_BE2_newton_projection_stress_diagnostics_fixture:NoBoundaryWarning', ...
            'projection-stress final q should be close to the lower boundary.');
    end
    qbar_error = qbar_policy_error(current.opts_relevant);
    assert_below(qbar_error, 0, 'qbar raw mutation');
    if before.bytes ~= after.bytes || before.datenum ~= after.datenum
        error('test_BE2_newton_projection_stress_diagnostics_fixture:FixtureRewritten', ...
            'fixture file changed during test.');
    end

    diag = struct();
    diag.fixture_bytes = before.bytes;
    diag.initial_residual_norm = current.initial_residual_norm;
    diag.final_residual_norm = current.final_residual_norm;
    diag.residual_reduction_ratio = current.residual_reduction_ratio;
    diag.iterations = current.iterations;
    diag.converged = current.converged;
    diag.reason = current.reason;
    diag.alpha_history = current.alpha_history;
    diag.gmres_relres = current.gmres_relres;
    diag.q_min_distance_to_lower_final = current.q_min_distance_to_lower_history(end);
    diag.q_min_distance_to_upper_final = current.q_min_distance_to_upper_history(end);
    diag.qbar_raw_mutation_inf = qbar_error;
end

function err = qbar_policy_error(opts_relevant)
    s = load(fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_residual_projection_stress_case_v1.mat'), 'case_data');
    base = s.case_data;
    ops = BE2_periodic_operators(base.Nx, base.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(opts_relevant);
    ctx_before = BE2_make_Q_residual_context_periodic( ...
        base.q_cur, base.q_prev, base.v_cur, base.v_prev, ops, base.params, opts);
    qbar_raw_before = ctx_before.qbar_raw;
    BE2_newton_smoke_solve(base.U_new_vec, base.q_cur, base.q_prev, ...
        base.v_cur, base.v_prev, base.p_cur, ops, base.params, opts);
    ctx_after = BE2_make_Q_residual_context_periodic( ...
        base.q_cur, base.q_prev, base.v_cur, base.v_prev, ops, base.params, opts);
    err = norm(ctx_after.qbar_raw(:) - qbar_raw_before(:), inf);
    if ctx_before.proj_info.projection_count <= 0 || ...
            norm(ctx_before.qbar_proj(:) - ctx_before.qbar_raw(:), inf) <= 1.0e-8
        error('test_BE2_newton_projection_stress_diagnostics_fixture:ProjectionPolicyFailed', ...
            'projection-stress input should project closure qbar.');
    end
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
        error('test_BE2_newton_projection_stress_diagnostics_fixture:MetadataMismatch', ...
            'fixture metadata mismatch.');
    end
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_newton_projection_stress_diagnostics_fixture:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
