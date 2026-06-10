function diag = test_BE2_residual_regression_fixture()
%TEST_BE2_RESIDUAL_REGRESSION_FIXTURE Baseline coupled residual regression.
    case_data = load_case('BE2_residual_regression_case_v1.mat');
    [R, terms, RQ, Rv] = evaluate_case(case_data);

    tol = struct('abs_tol', 1.0e-11, 'rel_tol', 1.0e-10);
    cmp_R = BE2_compare_residuals(R, case_data.expected_R, tol);
    cmp_RQ = BE2_compare_residuals(RQ, case_data.expected_RQ, tol);
    cmp_Rv = BE2_compare_residuals(Rv, case_data.expected_Rv, tol);
    assert_compare(cmp_R, 'R');
    assert_compare(cmp_RQ, 'RQ');
    assert_compare(cmp_Rv, 'Rv');

    norm_error = max(abs([terms.R_norm - case_data.expected_R_norm, ...
        terms.RQ_norm - case_data.expected_RQ_norm, ...
        terms.Rv_norm - case_data.expected_Rv_norm]));
    projection_count_error = abs(terms.projection_count - case_data.expected_projection_count);
    projection_correction_error = abs(terms.max_projection_correction ...
        - case_data.expected_max_projection_correction);
    radau_error = abs(terms.radau_nq - case_data.expected_radau_nq);

    assert_below(norm_error, 1e-12, 'residual norm regression');
    assert_below(projection_count_error, 0, 'projection count regression');
    assert_below(projection_correction_error, 1e-14, 'projection correction regression');
    assert_below(radau_error, 0, 'Radau nq regression');

    diag = struct();
    diag.R_absolute_error = cmp_R.absolute_error;
    diag.R_relative_error = cmp_R.relative_error;
    diag.RQ_absolute_error = cmp_RQ.absolute_error;
    diag.RQ_relative_error = cmp_RQ.relative_error;
    diag.Rv_absolute_error = cmp_Rv.absolute_error;
    diag.Rv_relative_error = cmp_Rv.relative_error;
    diag.norm_error = norm_error;
    diag.projection_count = terms.projection_count;
    diag.max_projection_correction = terms.max_projection_correction;
    diag.R_norm = terms.R_norm;
    diag.RQ_norm = terms.RQ_norm;
    diag.Rv_norm = terms.Rv_norm;
end

function case_data = load_case(filename)
    fixture_path = fullfile(fileparts(mfilename('fullpath')), 'fixtures', filename);
    s = load(fixture_path, 'case_data');
    case_data = s.case_data;
end

function [R, terms, RQ, Rv] = evaluate_case(case_data)
    ops = BE2_periodic_operators(case_data.Nx, case_data.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(case_data.opts_relevant);
    [R, terms] = BE2_residual_coupled_second_order_periodic( ...
        case_data.U_new_vec, case_data.q_cur, case_data.q_prev, ...
        case_data.v_cur, case_data.v_prev, case_data.p_cur, ...
        ops, case_data.params, opts);
    [RQ, Rv] = BE2_unpack_unknown_qv(R, ops);
end

function assert_compare(cmp, name)
    if ~cmp.passed
        error('test_BE2_residual_regression_fixture:CompareFailed', ...
            '%s abs %.16e rel %.16e exceeded tolerances.', ...
            name, cmp.absolute_error, cmp.relative_error);
    end
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_residual_regression_fixture:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
