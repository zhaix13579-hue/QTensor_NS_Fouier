function diag = test_BE2_residual_component_norms()
%TEST_BE2_RESIDUAL_COMPONENT_NORMS Tests coupled residual norm diagnostics.
    case_data = load_case('BE2_residual_regression_case_v1.mat');
    ops = BE2_periodic_operators(case_data.Nx, case_data.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(case_data.opts_relevant);

    [R, terms] = BE2_residual_coupled_second_order_periodic( ...
        case_data.U_new_vec, case_data.q_cur, case_data.q_prev, ...
        case_data.v_cur, case_data.v_prev, case_data.p_cur, ...
        ops, case_data.params, opts);
    R_before = R;
    left_before = terms.Q.left;
    norms = BE2_residual_component_norms(R, terms, ops, case_data.params, opts);

    fields = fieldnames(norms);
    for k = 1:numel(fields)
        value = norms.(fields{k});
        if ~isscalar(value) || ~isfinite(value) || value < 0
            error('test_BE2_residual_component_norms:InvalidNorm', ...
                'norms.%s must be finite and nonnegative.', fields{k});
        end
    end

    if norms.Q_Iplus_norm <= 1e-12 || norms.V_pressure_norm <= 1e-12 ...
            || norms.V_viscous_norm <= 1e-12 || norms.V_divNmu_norm <= 1e-12
        error('test_BE2_residual_component_norms:UnexpectedZeroSmoothNorm', ...
            'smooth fixture should have nonzero major component norms.');
    end
    mutation_error = max(norm(R(:) - R_before(:), inf), norm(terms.Q.left(:) - left_before(:), inf));
    assert_below(mutation_error, 0, 'diagnostic mutation');

    zero = zero_velocity_norms(case_data, ops, opts);
    assert_below(zero.Q_advection_norm, 5e-13, 'zero Q advection norm');
    assert_below(zero.Q_kappaN_norm, 5e-13, 'zero Q kappaN norm');
    assert_below(zero.V_advection_norm, 5e-13, 'zero V advection norm');
    assert_below(zero.V_pressure_norm, 5e-13, 'zero V pressure norm');
    assert_below(zero.V_viscous_norm, 5e-13, 'zero V viscous norm');
    assert_below(zero.V_divKM4_norm, 5e-13, 'zero V divKM4 norm');

    diag = struct();
    diag.R_norm = norms.R_norm;
    diag.RQ_norm = norms.RQ_norm;
    diag.Rv_norm = norms.Rv_norm;
    diag.Q_advection_norm = norms.Q_advection_norm;
    diag.Q_Iplus_norm = norms.Q_Iplus_norm;
    diag.Q_kappaN_norm = norms.Q_kappaN_norm;
    diag.V_advection_norm = norms.V_advection_norm;
    diag.V_pressure_norm = norms.V_pressure_norm;
    diag.V_viscous_norm = norms.V_viscous_norm;
    diag.V_divNmu_norm = norms.V_divNmu_norm;
    diag.V_divKM4_norm = norms.V_divKM4_norm;
    diag.V_gradQmu_norm = norms.V_gradQmu_norm;
    diag.zero_Q_advection_norm = zero.Q_advection_norm;
    diag.zero_V_advection_norm = zero.V_advection_norm;
    diag.zero_V_pressure_norm = zero.V_pressure_norm;
    diag.zero_V_viscous_norm = zero.V_viscous_norm;
    diag.zero_V_divKM4_norm = zero.V_divKM4_norm;
end

function norms = zero_velocity_norms(case_data, ops, opts)
    v_zero = zeros(ops.Ny, ops.Nx, 3);
    p_zero = zeros(ops.Ny, ops.Nx);
    [q_new, ~] = BE2_unpack_unknown_qv(case_data.U_new_vec, ops);
    U_zero = BE2_pack_unknown_qv(q_new, v_zero);
    [R, terms] = BE2_residual_coupled_second_order_periodic( ...
        U_zero, case_data.q_cur, case_data.q_prev, ...
        v_zero, v_zero, p_zero, ops, case_data.params, opts);
    norms = BE2_residual_component_norms(R, terms, ops, case_data.params, opts);
end

function case_data = load_case(filename)
    fixture_path = fullfile(fileparts(mfilename('fullpath')), 'fixtures', filename);
    s = load(fixture_path, 'case_data');
    case_data = s.case_data;
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_residual_component_norms:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
