function diag = test_BE2_newton_smoke_step_fixtures_unchanged()
%TEST_BE2_NEWTON_SMOKE_STEP_FIXTURES_UNCHANGED Fixture hash guard.
    root = fileparts(fileparts(mfilename('fullpath')));
    fixtures = { ...
        'BE2_coupled_directional_audit_case_v1.mat', ...
        'BE2_picard_smoke_diagnostics_case_v1.mat', ...
        'BE2_residual_projection_stress_case_v1.mat', ...
        'BE2_residual_regression_case_v1.mat', ...
        'BE2_newton_smoke_diagnostics_case_v1.mat', ...
        'BE2_newton_projection_stress_diagnostics_case_v1.mat'};
    expected = { ...
        '80bb3e6973f7d11d833592a7049abcaa0d72145db6e3c0f3174eeff61a0055a7', ...
        'a305d560778ffb0a7ea2e81abec6491e212c601b88e60c52dbfaa84058b0e3df', ...
        '76f416e2b720c9ef1c518a6abb2b06823ec35c1411245c4d8e268a30d26ac8ad', ...
        'ced39508124b5528a059ec7e68fbe41a2c8191cb079ecc51e292b738a6a5e2ca', ...
        'de422ab9e40896ff91b0d568c8faf1beafa26567a3de9bbd3ecc2ee47f7cf451', ...
        '320ef92c04d982360af68d376b740d413a0e572ce0afe594b46a539b9564b457'};

    hashes_before = fixture_hashes(root, fixtures);
    assert_hashes(hashes_before, expected, fixtures, 'before');
    run_one_step();
    hashes_after = fixture_hashes(root, fixtures);
    assert_hashes(hashes_after, expected, fixtures, 'after');

    reg_diag = test_BE2_residual_regression_fixture();
    jvp_diag = test_BE2_jvp_operator_matches_direct();
    assert_below(reg_diag.R_relative_error, 1.0e-14, 'residual regression');
    assert_below(jvp_diag.jvp_relative_error, 1.0e-14, 'operator/direct JVP');

    diag = struct();
    diag.fixture_count = numel(fixtures);
    diag.regression_relative_error = reg_diag.R_relative_error;
    diag.operator_direct_jvp_error = jvp_diag.jvp_relative_error;
end

function hashes = fixture_hashes(root, fixtures)
    hashes = cell(size(fixtures));
    for k = 1:numel(fixtures)
        path = fullfile(root, 'tests', 'fixtures', fixtures{k});
        [status, out] = system(sprintf('sha256sum "%s"', path));
        if status ~= 0
            error('test_BE2_newton_smoke_step_fixtures_unchanged:HashFailed', ...
                'could not hash %s.', fixtures{k});
        end
        parts = strsplit(strtrim(out));
        hashes{k} = parts{1};
    end
end

function assert_hashes(actual, expected, fixtures, label)
    for k = 1:numel(fixtures)
        if ~strcmp(actual{k}, expected{k})
            error('test_BE2_newton_smoke_step_fixtures_unchanged:HashMismatch', ...
                '%s hash mismatch for %s.', label, fixtures{k});
        end
    end
end

function run_one_step()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'gmres_tol', 1.0e-7, ...
        'gmres_maxit', 30, 'newton_smoke_max_iter', 6));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
    BE2_step2_newton_smoke(fields.q_prev, fields.q_cur, fields.v_prev, ...
        fields.v_cur, fields.p_cur, ops, params, opts);
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_newton_smoke_step_fixtures_unchanged:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
