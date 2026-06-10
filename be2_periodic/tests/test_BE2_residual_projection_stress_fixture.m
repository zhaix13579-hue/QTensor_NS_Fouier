function diag = test_BE2_residual_projection_stress_fixture()
%TEST_BE2_RESIDUAL_PROJECTION_STRESS_FIXTURE Regression for projected qbar policy.
    case_data = load_case('BE2_residual_projection_stress_case_v1.mat');
    ops = BE2_periodic_operators(case_data.Nx, case_data.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(case_data.opts_relevant);

    [R, terms] = BE2_residual_coupled_second_order_periodic( ...
        case_data.U_new_vec, case_data.q_cur, case_data.q_prev, ...
        case_data.v_cur, case_data.v_prev, case_data.p_cur, ...
        ops, case_data.params, opts);
    [RQ, Rv] = BE2_unpack_unknown_qv(R, ops);

    tol = struct('abs_tol', 1.0e-11, 'rel_tol', 1.0e-10);
    cmp_R = BE2_compare_residuals(R, case_data.expected_R, tol);
    cmp_RQ = BE2_compare_residuals(RQ, case_data.expected_RQ, tol);
    cmp_Rv = BE2_compare_residuals(Rv, case_data.expected_Rv, tol);
    assert_compare(cmp_R, 'R');
    assert_compare(cmp_RQ, 'RQ');
    assert_compare(cmp_Rv, 'Rv');

    if terms.projection_count <= 0
        error('test_BE2_residual_projection_stress_fixture:NoProjection', ...
            'projection stress fixture must trigger projection.');
    end
    qbar_expected = BE2_compute_qbar(case_data.q_cur, case_data.q_prev, opts);
    qbar_raw_error = norm(terms.ctx.qbar_raw(:) - qbar_expected(:), inf);
    qbar_proj_change = norm(terms.ctx.qbar_proj(:) - terms.ctx.qbar_raw(:), inf);
    qepsilon_error = qepsilon_admissibility_error(terms.ctx.qbar_proj, opts.epsilon_projection);

    projection_count_error = abs(terms.projection_count - case_data.expected_projection_count);
    projection_correction_error = abs(terms.max_projection_correction ...
        - case_data.expected_max_projection_correction);

    assert_below(qbar_raw_error, 0, 'qbar raw mutation');
    if qbar_proj_change <= 1e-8
        error('test_BE2_residual_projection_stress_fixture:ProjectionPolicyFailed', ...
            'qbar_proj should differ from qbar_raw in stress fixture.');
    end
    assert_below(qepsilon_error, 2e-13, 'Q-epsilon admissibility');
    assert_below(projection_count_error, 0, 'projection count regression');
    assert_below(projection_correction_error, 1e-13, 'projection correction regression');

    diag = struct();
    diag.R_absolute_error = cmp_R.absolute_error;
    diag.R_relative_error = cmp_R.relative_error;
    diag.RQ_relative_error = cmp_RQ.relative_error;
    diag.Rv_relative_error = cmp_Rv.relative_error;
    diag.projection_count = terms.projection_count;
    diag.max_projection_correction = terms.max_projection_correction;
    diag.qbar_raw_error_inf = qbar_raw_error;
    diag.qbar_proj_minus_raw_inf = qbar_proj_change;
    diag.qepsilon_admissibility_error = qepsilon_error;
end

function case_data = load_case(filename)
    fixture_path = fullfile(fileparts(mfilename('fullpath')), 'fixtures', filename);
    s = load(fixture_path, 'case_data');
    case_data = s.case_data;
end

function err = qepsilon_admissibility_error(q, epsilon)
    Q = BE2_q5_to_Qmat(q);
    lower = -1/3 + epsilon;
    upper = 2/3 - 2 * epsilon;
    err = 0;
    for j = 1:size(q, 1)
        for i = 1:size(q, 2)
            Qloc = squeeze(Q(j, i, :, :));
            eigsQ = eig((Qloc + Qloc.') / 2);
            err = max(err, abs(trace(Qloc)));
            err = max(err, norm(Qloc - Qloc.', inf));
            err = max(err, max(lower - eigsQ));
            err = max(err, max(eigsQ - upper));
        end
    end
end

function assert_compare(cmp, name)
    if ~cmp.passed
        error('test_BE2_residual_projection_stress_fixture:CompareFailed', ...
            '%s abs %.16e rel %.16e exceeded tolerances.', ...
            name, cmp.absolute_error, cmp.relative_error);
    end
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_residual_projection_stress_fixture:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
