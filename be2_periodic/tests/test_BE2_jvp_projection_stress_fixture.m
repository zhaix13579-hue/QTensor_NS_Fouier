function diag = test_BE2_jvp_projection_stress_fixture()
%TEST_BE2_JVP_PROJECTION_STRESS_FIXTURE Audit JVP with projected frozen context.
    s = load(fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_residual_projection_stress_case_v1.mat'), 'case_data');
    case_data = s.case_data;
    ops = BE2_periodic_operators(case_data.Nx, case_data.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(case_data.opts_relevant);
    [q_base, v_base] = BE2_unpack_unknown_qv(case_data.U_new_vec, ops);
    dq = smooth_direction_q(ops);
    dv = smooth_direction_v(ops);
    dU = BE2_pack_unknown_qv(dq, dv);
    dU = dU ./ norm(dU(:), 2);

    op = BE2_make_jvp_operator_periodic( ...
        case_data.U_new_vec, case_data.q_cur, case_data.q_prev, ...
        case_data.v_cur, case_data.v_prev, case_data.p_cur, ops, case_data.params, opts);
    qbar_before = op.ctx.qbar_raw;
    JdU = BE2_apply_jvp_operator_periodic(op, dU);
    qbar_after_error = norm(op.ctx.qbar_raw(:) - qbar_before(:), inf);
    fd_err = finite_difference_error(op, dU, case_data, ops, opts, 1e-6);

    if op.ctx.proj_info.projection_count <= 0
        error('test_BE2_jvp_projection_stress_fixture:NoProjection', ...
            'projection-stress fixture should trigger projection.');
    end
    if any(~isfinite(JdU(:)))
        error('test_BE2_jvp_projection_stress_fixture:NonFinite', 'JVP contains NaN/Inf.');
    end
    assert_below(qbar_after_error, 0, 'qbar raw mutation');
    assert_below(fd_err, 5e-6, 'projection-stress JVP finite-difference audit');
    if norm(op.ctx.qbar_proj(:) - op.ctx.qbar_raw(:), inf) <= 1e-8
        error('test_BE2_jvp_projection_stress_fixture:ProjectionPolicyFailed', ...
            'qbar_proj should differ from qbar_raw in stress fixture.');
    end

    diag = struct();
    diag.projection_count = op.ctx.proj_info.projection_count;
    diag.max_projection_correction = op.ctx.proj_info.max_correction_inf;
    diag.qbar_after_error = qbar_after_error;
    diag.qbar_proj_minus_raw_inf = norm(op.ctx.qbar_proj(:) - op.ctx.qbar_raw(:), inf);
    diag.fd_relative_error = fd_err;
    diag.JdU_norm = norm(JdU(:), 2);
    diag.q_base_norm = norm(q_base(:), 2);
    diag.v_base_norm = norm(v_base(:), 2);
end

function err = finite_difference_error(op, dU, case_data, ops, opts, eps_fd)
    JdU = BE2_apply_jvp_operator_periodic(op, dU);
    R_plus = BE2_residual_coupled_second_order_periodic( ...
        op.U_base_vec + eps_fd .* dU, case_data.q_cur, case_data.q_prev, ...
        case_data.v_cur, case_data.v_prev, case_data.p_cur, ops, case_data.params, opts);
    R_minus = BE2_residual_coupled_second_order_periodic( ...
        op.U_base_vec - eps_fd .* dU, case_data.q_cur, case_data.q_prev, ...
        case_data.v_cur, case_data.v_prev, case_data.p_cur, ops, case_data.params, opts);
    fd = (R_plus - R_minus) ./ (2 * eps_fd);
    err = norm(JdU(:) - fd(:), 2) / max(1, norm(fd(:), 2));
end

function dq = smooth_direction_q(ops)
    dq = zeros(ops.Ny, ops.Nx, 5);
    dq(:, :, 1) = 0.10 * sin(ops.X + 0.3);
    dq(:, :, 2) = 0.06 * cos(ops.Y - 0.1);
    dq(:, :, 3) = 0.04 * sin(ops.X + ops.Y);
    dq(:, :, 4) = 0.03 * cos(ops.X - ops.Y);
    dq(:, :, 5) = 0.02 * sin(2 * ops.X - ops.Y);
end

function dv = smooth_direction_v(ops)
    dv = zeros(ops.Ny, ops.Nx, 3);
    dv(:, :, 1) = 0.2 * cos(ops.X);
    dv(:, :, 2) = 0.15 * sin(ops.Y + 0.2);
    dv(:, :, 3) = 0.1 * cos(ops.X - ops.Y);
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_jvp_projection_stress_fixture:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
