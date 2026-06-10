function diag = test_BE2_gmres_jvp_operator_smoke()
%TEST_BE2_GMRES_JVP_OPERATOR_SMOKE Smoke-test MATLAB gmres with analytic JVP op.
    s = load(fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_coupled_directional_audit_case_v1.mat'), 'audit');
    audit = s.audit;
    ops = BE2_periodic_operators(audit.Nx, audit.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(audit.opts_relevant);
    op = BE2_make_jvp_operator_periodic( ...
        audit.U_base, audit.q_cur, audit.q_prev, audit.v_cur, audit.v_prev, ...
        audit.p_cur, ops, audit.params, opts);

    restart = [];
    tol = 1.0e-4;
    maxit = 20;
    [dU, flag, relres, iter, resvec] = gmres(op.apply, -op.R_base, restart, tol, maxit);
    linres = op.apply(dU) + op.R_base;
    linres_rel = norm(linres(:), 2) / norm(op.R_base(:), 2);

    if any(~isfinite(dU(:))) || any(~isfinite(resvec(:))) || ~isfinite(linres_rel)
        error('test_BE2_gmres_jvp_operator_smoke:NonFinite', 'GMRES output contains NaN/Inf.');
    end
    if resvec(end) >= resvec(1)
        error('test_BE2_gmres_jvp_operator_smoke:NoResidualDecrease', ...
            'GMRES residual did not decrease.');
    end
    if linres_rel >= 1
        error('test_BE2_gmres_jvp_operator_smoke:LinearResidualTooLarge', ...
            'linearized residual ratio %.16e >= 1.', linres_rel);
    end

    diag = struct();
    diag.flag = flag;
    diag.relres = relres;
    diag.iter = iter;
    diag.resvec_initial = resvec(1);
    diag.resvec_final = resvec(end);
    diag.resvec_reduction_ratio = resvec(end) / resvec(1);
    diag.linear_residual_relative = linres_rel;
    diag.correction_norm = norm(dU(:), 2);
end
