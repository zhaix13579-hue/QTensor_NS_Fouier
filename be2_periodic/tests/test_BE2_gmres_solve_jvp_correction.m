function diag = test_BE2_gmres_solve_jvp_correction()
%TEST_BE2_GMRES_SOLVE_JVP_CORRECTION Tests Round 12 linear correction wrapper.
    s = load(fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_coupled_directional_audit_case_v1.mat'), 'audit');
    audit = s.audit;
    ops = BE2_periodic_operators(audit.Nx, audit.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(audit.opts_relevant);
    opts.gmres_tol = 1.0e-6;
    opts.gmres_maxit = 30;

    op = BE2_make_jvp_operator_periodic( ...
        audit.U_base, audit.q_cur, audit.q_prev, audit.v_cur, audit.v_prev, ...
        audit.p_cur, ops, audit.params, opts);
    [deltaU, lin_info] = BE2_gmres_solve_jvp_correction(op, op.R_base, opts);
    linres = BE2_apply_jvp_operator_periodic(op, deltaU) + op.R_base;
    linres_ratio = norm(linres(:), 2) / norm(op.R_base(:), 2);

    if any(~isfinite(deltaU(:))) || any(~isfinite(lin_info.resvec(:))) || ~isfinite(linres_ratio)
        error('test_BE2_gmres_solve_jvp_correction:NonFinite', ...
            'GMRES correction output contains NaN/Inf.');
    end
    if ~lin_info.used_analytic_jvp
        error('test_BE2_gmres_solve_jvp_correction:NotAnalyticJVP', ...
            'linear correction must report analytic JVP usage.');
    end
    if linres_ratio >= 1.0e-4
        error('test_BE2_gmres_solve_jvp_correction:LinearResidualTooLarge', ...
            'linear residual ratio %.16e >= 1e-4.', linres_ratio);
    end
    if lin_info.final_linear_residual_norm >= lin_info.initial_linear_residual_norm
        error('test_BE2_gmres_solve_jvp_correction:NoDecrease', ...
            'linear residual did not decrease.');
    end

    diag = struct();
    diag.flag = lin_info.flag;
    diag.relres = lin_info.relres;
    diag.iter = lin_info.iter;
    diag.linear_residual_ratio = linres_ratio;
    diag.deltaU_norm = norm(deltaU(:), 2);
    diag.used_analytic_jvp = lin_info.used_analytic_jvp;
end
