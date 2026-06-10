function diag = test_BE2_q_margin_diagnostics()
%TEST_BE2_Q_MARGIN_DIAGNOSTICS Boundary distance diagnostics for q-fields.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    opts = BE2_default_options(struct('q_boundary_warning_margin', 1.0e-3));

    near_iso = constant_q_from_eigs(ops, [0.02, -0.01, -0.01]);
    lower_close = constant_q_from_eigs(ops, [-1/3 + 5.0e-4, 0.20, 1/3 - 5.0e-4 - 0.20]);
    upper_close = constant_q_from_eigs(ops, [2/3 - 5.0e-4, -0.5 * (2/3 - 5.0e-4), ...
        -0.5 * (2/3 - 5.0e-4)]);
    out_of_range = constant_q_from_eigs(ops, [-0.40, 0.10, 0.30]);

    m_iso = BE2_q_margin_diagnostics(near_iso, opts);
    m_lower = BE2_q_margin_diagnostics(lower_close, opts);
    m_upper = BE2_q_margin_diagnostics(upper_close, opts);
    m_bad = BE2_q_margin_diagnostics(out_of_range, opts);
    m_stress = projection_stress_final_margin(opts);

    if ~m_iso.is_admissible || m_iso.is_close_to_boundary
        error('test_BE2_q_margin_diagnostics:NearIsoFailed', ...
            'near-isotropic q should be admissible and away from boundary.');
    end
    if ~m_lower.is_admissible || ~m_lower.is_close_to_boundary
        error('test_BE2_q_margin_diagnostics:LowerCloseFailed', ...
            'lower-close q should be admissible and flagged close to boundary.');
    end
    if ~m_upper.is_admissible || ~m_upper.is_close_to_boundary
        error('test_BE2_q_margin_diagnostics:UpperCloseFailed', ...
            'upper-close q should be admissible and flagged close to boundary.');
    end
    if m_bad.is_admissible || m_bad.num_violations == 0
        error('test_BE2_q_margin_diagnostics:BadFailed', ...
            'out-of-range q should be inadmissible.');
    end
    if ~m_stress.is_admissible || ~m_stress.is_close_to_boundary
        error('test_BE2_q_margin_diagnostics:StressMarginFailed', ...
            'projection-stress final q should be admissible and close to lower boundary.');
    end
    assert_below(abs(m_lower.min_distance_to_lower - 5.0e-4), 1.0e-13, ...
        'lower distance');
    assert_below(abs(m_upper.min_distance_to_upper - 5.0e-4), 1.0e-13, ...
        'upper distance');
    if any(~isfinite([m_iso.min_lambda, m_lower.min_lambda, m_upper.max_lambda, ...
            m_bad.min_lambda, m_stress.min_distance_to_lower]))
        error('test_BE2_q_margin_diagnostics:NonFinite', 'margin diagnostics contain NaN/Inf.');
    end

    diag = struct();
    diag.near_iso_min_distance_to_lower = m_iso.min_distance_to_lower;
    diag.lower_close_distance = m_lower.min_distance_to_lower;
    diag.upper_close_distance = m_upper.min_distance_to_upper;
    diag.bad_num_violations = m_bad.num_violations;
    diag.stress_min_lambda = m_stress.min_lambda;
    diag.stress_max_lambda = m_stress.max_lambda;
    diag.stress_min_distance_to_lower = m_stress.min_distance_to_lower;
    diag.stress_min_distance_to_upper = m_stress.min_distance_to_upper;
    diag.stress_is_close_to_boundary = m_stress.is_close_to_boundary;
end

function q = constant_q_from_eigs(ops, lambdas)
    Q = diag(lambdas);
    qv = BE2_Qmat_to_q5(Q);
    q = zeros(ops.Ny, ops.Nx, 5);
    for c = 1:5
        q(:, :, c) = qv(c);
    end
end

function margin = projection_stress_final_margin(opts)
    s = load(fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_residual_projection_stress_case_v1.mat'), 'case_data');
    case_data = s.case_data;
    ops = BE2_periodic_operators(case_data.Nx, case_data.Ny, 2*pi, 2*pi);
    run_opts = BE2_default_options(case_data.opts_relevant);
    run_opts.gmres_tol = 1.0e-6;
    run_opts.gmres_maxit = 30;
    run_opts.newton_smoke_max_iter = 3;
    run_opts.q_boundary_warning_margin = opts.q_boundary_warning_margin;
    [U_sol, ~] = BE2_newton_smoke_solve( ...
        case_data.U_new_vec, case_data.q_cur, case_data.q_prev, ...
        case_data.v_cur, case_data.v_prev, case_data.p_cur, ops, case_data.params, run_opts);
    [q_sol, ~] = BE2_unpack_unknown_qv(U_sol, ops);
    margin = BE2_q_margin_diagnostics(q_sol, run_opts);
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_q_margin_diagnostics:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
