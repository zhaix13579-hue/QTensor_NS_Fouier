function diag = test_BE2_residual_step1_full_parameter_periodic()
%TEST_BE2_RESIDUAL_STEP1_FULL_PARAMETER_PERIODIC Full-parameter startup residual.
    [U_new, q_old, v_old, p_old, ops, opts] = setup_fields();

    params_norm = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 1.0, 'zeta', 1.0, 'I22', 1.0, 'm0', 1.0, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    closure_norm = BE2_closure_from_qbar_periodic(q_old, params_norm, opts);
    qv_old = BE2_pack_unknown_qv(q_old, v_old);
    R_fft_norm = BE2_residual_step1_periodic(U_new, qv_old, p_old, ...
        closure_norm, ops, params_norm, opts);
    R_full_norm = BE2_residual_step1_full_parameter_periodic(U_new, q_old, ...
        v_old, p_old, closure_norm, ops, params_norm, opts);
    normalized_match_inf = norm(R_fft_norm(:) - R_full_norm(:), inf);
    if normalized_match_inf > 2.0e-13
        error('test_BE2_residual_step1_full_parameter_periodic:NormalizedMismatch', ...
            'full-parameter startup must reduce to FFT startup for normalized coefficients.');
    end

    params_cur = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    closure_cur = BE2_closure_from_qbar_periodic(q_old, params_cur, opts);
    [R_full_cur, terms] = BE2_residual_step1_full_parameter_periodic(U_new, ...
        q_old, v_old, p_old, closure_cur, ops, params_cur, opts);
    if ~isvector(R_full_cur) || numel(R_full_cur) ~= 8 * ops.Nx * ops.Ny || ...
            any(~isfinite(R_full_cur(:)))
        error('test_BE2_residual_step1_full_parameter_periodic:BadResidual', ...
            'full-parameter startup residual has wrong shape or nonfinite values.');
    end
    expected_km4 = params_cur.c * params_cur.zeta * params_cur.I22 * ...
        params_cur.dt / params_cur.m0;
    if abs(terms.c - params_cur.c) > eps || ...
            abs(terms.km4_coeff - expected_km4) > 10 * eps
        error('test_BE2_residual_step1_full_parameter_periodic:BadCoefficients', ...
            'full-parameter startup terms report wrong coefficients.');
    end
    if terms.closure_old_projection_count ~= closure_cur.proj_info.projection_count
        error('test_BE2_residual_step1_full_parameter_periodic:BadClosurePolicy', ...
            'residual did not use supplied old-time closure.');
    end
    src = fileread(which('BE2_residual_step1_full_parameter_periodic'));
    if contains(src, 'BE2_make_Q_residual_context_periodic') || ...
            contains(src, 'BE2_project_velocity_second_order')
        error('test_BE2_residual_step1_full_parameter_periodic:ForbiddenDependency', ...
            'startup residual must not use second-order qbar context or projection.');
    end

    diag = struct();
    diag.normalized_match_inf = normalized_match_inf;
    diag.residual_norm = norm(R_full_cur(:), 2);
    diag.c = terms.c;
    diag.km4_coeff = terms.km4_coeff;
    diag.uses_old_closure = true;
end

function [U_new, q_old, v_old, p_old, ops, opts] = setup_fields()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
    q_old = fields.q_cur;
    v_old = fields.v_cur;
    U_new = BE2_pack_unknown_qv(fields.q_new, fields.v_tilde_new);
    p_old = fields.p_cur;
end
