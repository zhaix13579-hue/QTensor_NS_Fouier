function diag = test_BE2_scaling_diagnostics_no_formula_change()
%TEST_BE2_SCALING_DIAGNOSTICS_NO_FORMULA_CHANGE Scaling diagnostics are read-only.
    op = make_audit_operator();
    dU = deterministic_direction(op.ops);
    J_before = BE2_apply_jvp_operator_periodic(op, dU);
    R_before = op.R_base;
    qbar_before = op.ctx.qbar_raw;

    scales = BE2_estimate_qv_block_scales(op, op.opts);
    scaled_op = BE2_make_scaled_jvp_operator_diagnostic(op, scales, op.opts);
    BE2_apply_jvp_operator_periodic(op, scaled_op.from_scaled_solution(dU));
    cmp = BE2_compare_unscaled_scaled_gmres(op, op.opts);
    BE2_scaling_diagnostics_summary(cmp);

    J_after = BE2_apply_jvp_operator_periodic(op, dU);
    jvp_error = norm(J_after(:) - J_before(:), inf);
    residual_error = norm(op.R_base(:) - R_before(:), inf);
    qbar_error = norm(op.ctx.qbar_raw(:) - qbar_before(:), inf);

    assert_below(jvp_error, 0, 'JVP mutation');
    assert_below(residual_error, 0, 'residual mutation');
    assert_below(qbar_error, 0, 'qbar mutation');

    reg_diag = test_BE2_residual_regression_fixture();
    op_diag = test_BE2_jvp_operator_matches_direct();
    assert_below(reg_diag.R_relative_error, 1.0e-14, 'regression fixture');
    assert_below(op_diag.jvp_relative_error, 1.0e-14, 'operator/direct JVP');

    diag = struct();
    diag.jvp_mutation_inf = jvp_error;
    diag.residual_mutation_inf = residual_error;
    diag.qbar_mutation_inf = qbar_error;
    diag.regression_relative_error = reg_diag.R_relative_error;
    diag.operator_direct_jvp_error = op_diag.jvp_relative_error;
    diag.scaled_explicit_linear_residual_ratio = cmp.scaled.explicit_linear_residual_ratio;
end

function dU = deterministic_direction(ops)
    q = zeros(ops.Ny, ops.Nx, 5);
    v = zeros(ops.Ny, ops.Nx, 3);
    q(:, :, 1) = 0.07 * sin(ops.X + 0.1);
    q(:, :, 2) = 0.04 * cos(ops.Y - 0.2);
    q(:, :, 3) = 0.03 * sin(ops.X + ops.Y);
    q(:, :, 4) = 0.02 * cos(ops.X - ops.Y);
    q(:, :, 5) = 0.01 * sin(2 * ops.X - ops.Y);
    v(:, :, 1) = 0.06 * cos(ops.X);
    v(:, :, 2) = 0.05 * sin(ops.Y);
    v(:, :, 3) = 0.03 * cos(ops.X - ops.Y);
    dU = BE2_pack_unknown_qv(q, v);
    dU = dU ./ norm(dU(:), 2);
end

function op = make_audit_operator()
    s = load(fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_coupled_directional_audit_case_v1.mat'), 'audit');
    audit = s.audit;
    ops = BE2_periodic_operators(audit.Nx, audit.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(audit.opts_relevant);
    op = BE2_make_jvp_operator_periodic( ...
        audit.U_base, audit.q_cur, audit.q_prev, audit.v_cur, audit.v_prev, ...
        audit.p_cur, ops, audit.params, opts);
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_scaling_diagnostics_no_formula_change:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
