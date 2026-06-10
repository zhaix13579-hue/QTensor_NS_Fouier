function diag = test_BE2_residual_fixtures_unchanged_after_solver()
%TEST_BE2_RESIDUAL_FIXTURES_UNCHANGED_AFTER_SOLVER Solver must not rewrite fixtures.
    fixture_path = fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_residual_regression_case_v1.mat');
    before = load(fixture_path, 'case_data');

    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.2, ...
        'eta', 0.8, 'c', 0.7, 'zeta', 1.0, 'I22', 0.9, 'm0', 1.3, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2e-2, ...
        'closure_diagnostics', true, 'picard_max_iter', 2, ...
        'picard_omega_q', 0.03, 'picard_omega_v', 0.03));
    fields = BE2_make_deterministic_fields(ops, params, opts, 41);
    U0 = BE2_initial_guess_second_order(fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, ops, params, opts);
    BE2_picard_smoke_solve(U0, fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, ...
        fields.p_cur, ops, params, opts);

    after = load(fixture_path, 'case_data');
    expected_error = max([norm(after.case_data.expected_R(:) - before.case_data.expected_R(:), inf), ...
        norm(after.case_data.expected_RQ(:) - before.case_data.expected_RQ(:), inf), ...
        norm(after.case_data.expected_Rv(:) - before.case_data.expected_Rv(:), inf)]);
    assert_below(expected_error, 0, 'fixture expected residual mutation');

    reg_ops = BE2_periodic_operators(after.case_data.Nx, after.case_data.Ny, 2*pi, 2*pi);
    reg_opts = BE2_default_options(after.case_data.opts_relevant);
    R = BE2_residual_coupled_second_order_periodic( ...
        after.case_data.U_new_vec, after.case_data.q_cur, after.case_data.q_prev, ...
        after.case_data.v_cur, after.case_data.v_prev, after.case_data.p_cur, ...
        reg_ops, after.case_data.params, reg_opts);
    cmp = BE2_compare_residuals(R, after.case_data.expected_R, ...
        struct('abs_tol', 1e-11, 'rel_tol', 1e-10));
    if ~cmp.passed
        error('test_BE2_residual_fixtures_unchanged_after_solver:RegressionFailed', ...
            'fixture regression failed after solver call.');
    end

    diag = struct();
    diag.fixture_expected_error = expected_error;
    diag.regression_absolute_error = cmp.absolute_error;
    diag.regression_relative_error = cmp.relative_error;
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_residual_fixtures_unchanged_after_solver:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
