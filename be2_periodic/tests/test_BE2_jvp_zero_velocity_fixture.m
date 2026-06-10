function diag = test_BE2_jvp_zero_velocity_fixture()
%TEST_BE2_JVP_ZERO_VELOCITY_FIXTURE Audit frozen-context JVP with zero velocities.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 8e-5, 'rho_s', 1.15, ...
        'eta', 0.75, 'c', 0.85, 'zeta', 1.05, 'I22', 0.9, 'm0', 1.25, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.12, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2e-2, ...
        'closure_diagnostics', true, 'debug_c24_zero', false));
    fields = BE2_make_deterministic_fields(ops, params, opts, 19);
    v_zero = zeros(ops.Ny, ops.Nx, 3);
    p_zero = zeros(ops.Ny, ops.Nx);
    U_base = BE2_pack_unknown_qv(fields.q_new, v_zero);
    dq = smooth_direction_q(ops);
    dv = smooth_direction_v(ops);
    dU_dq = BE2_pack_unknown_qv(dq, zeros(size(v_zero)));
    dU_mix = BE2_pack_unknown_qv(dq, dv);
    op = BE2_make_jvp_operator_periodic( ...
        U_base, fields.q_cur, fields.q_prev, v_zero, v_zero, p_zero, ops, params, opts);

    [JRQ_dq, JRv_dq, terms_dq] = unpack_jvp(op, dU_dq, ops);
    [~, ~, terms_mix] = unpack_jvp(op, dU_mix, ops);
    fd_err = finite_difference_error(op, dU_mix, fields, v_zero, p_zero, ops, params, opts, 1e-6);

    zero_Q_velocity_terms = max([norm(terms_dq.Q.Jadv(:), inf), norm(terms_dq.Q.DKN(:), inf)]);
    zero_V_dq_velocity_terms = max([norm(terms_dq.V.Jadv(:), inf), ...
        norm(terms_dq.V.Jvisc(:), inf), norm(terms_dq.V.JdivKM4(:), inf)]);
    if any(~isfinite([JRQ_dq(:); JRv_dq(:)]))
        error('test_BE2_jvp_zero_velocity_fixture:NonFinite', 'JVP contains NaN/Inf.');
    end
    assert_below(zero_Q_velocity_terms, 0, 'Q only-dq velocity terms');
    assert_below(zero_V_dq_velocity_terms, 0, 'V only-dq velocity terms');
    assert_below(fd_err, 5e-6, 'zero-velocity JVP finite-difference audit');
    if norm(terms_dq.V.JdivN(:), 2) <= 0 || norm(terms_dq.V.JgradQ(:), 2) <= 0
        error('test_BE2_jvp_zero_velocity_fixture:MissingDQTerms', ...
            'only-dq momentum JVP should retain divN and gradQ terms.');
    end

    diag = struct();
    diag.Q_only_dq_velocity_terms_inf = zero_Q_velocity_terms;
    diag.V_only_dq_velocity_terms_inf = zero_V_dq_velocity_terms;
    diag.V_only_dq_divN_norm = norm(terms_dq.V.JdivN(:), 2);
    diag.V_only_dq_gradQ_norm = norm(terms_dq.V.JgradQ(:), 2);
    diag.mixed_fd_relative_error = fd_err;
    diag.mixed_Jadv_norm = norm(terms_mix.V.Jadv(:), 2);
end

function [JRQ, JRv, terms] = unpack_jvp(op, dU, ops)
    [JdU, terms] = BE2_jvp_residual_coupled_second_order_periodic( ...
        op.U_base_vec, dU, op.q_cur, op.q_prev, op.v_cur, op.v_prev, op.p_cur, ...
        ops, op.params, op.opts);
    [JRQ, JRv] = BE2_unpack_unknown_qv(JdU, ops);
end

function err = finite_difference_error(op, dU, fields, v_zero, p_zero, ops, params, opts, eps_fd)
    JdU = BE2_apply_jvp_operator_periodic(op, dU);
    R_plus = BE2_residual_coupled_second_order_periodic( ...
        op.U_base_vec + eps_fd .* dU, fields.q_cur, fields.q_prev, v_zero, v_zero, ...
        p_zero, ops, params, opts);
    R_minus = BE2_residual_coupled_second_order_periodic( ...
        op.U_base_vec - eps_fd .* dU, fields.q_cur, fields.q_prev, v_zero, v_zero, ...
        p_zero, ops, params, opts);
    fd = (R_plus - R_minus) ./ (2 * eps_fd);
    err = norm(JdU(:) - fd(:), 2) / max(1, norm(fd(:), 2));
end

function dq = smooth_direction_q(ops)
    dq = zeros(ops.Ny, ops.Nx, 5);
    dq(:, :, 1) = 0.2 * sin(ops.X + 0.3);
    dq(:, :, 2) = 0.1 * cos(ops.Y - 0.1);
    dq(:, :, 3) = 0.08 * sin(ops.X + ops.Y);
    dq(:, :, 4) = 0.06 * cos(ops.X - ops.Y);
    dq(:, :, 5) = 0.05 * sin(2 * ops.X - ops.Y);
end

function dv = smooth_direction_v(ops)
    dv = zeros(ops.Ny, ops.Nx, 3);
    dv(:, :, 1) = 0.2 * cos(ops.X);
    dv(:, :, 2) = 0.15 * sin(ops.Y + 0.2);
    dv(:, :, 3) = 0.1 * cos(ops.X - ops.Y);
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_jvp_zero_velocity_fixture:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
