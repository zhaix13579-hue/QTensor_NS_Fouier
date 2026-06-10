function diag = test_BE2_scaled_jvp_operator_diagnostic()
%TEST_BE2_SCALED_JVP_OPERATOR_DIAGNOSTIC Tests scaled diagnostic wrapper.
    op = make_audit_operator();
    scales = BE2_estimate_qv_block_scales(op, op.opts);
    scaled_op = BE2_make_scaled_jvp_operator_diagnostic(op, scales, op.opts);
    y = deterministic_direction(op.ops);

    J_scaled = scaled_op.apply(y);
    deltaU = scaled_op.from_scaled_solution(y);
    J_manual = manual_res_scale(BE2_apply_jvp_operator_periodic(op, deltaU), scales, op.ops);
    rhs_scaled = scaled_op.to_scaled_rhs(-op.R_base);
    rhs_manual = manual_res_scale(-op.R_base, scales, op.ops);

    apply_error = norm(J_scaled(:) - J_manual(:), 2) / max(1, norm(J_manual(:), 2));
    rhs_error = norm(rhs_scaled(:) - rhs_manual(:), 2) / max(1, norm(rhs_manual(:), 2));
    if apply_error > 1.0e-14 || rhs_error > 1.0e-14
        error('test_BE2_scaled_jvp_operator_diagnostic:Mismatch', ...
            'scaled operator mismatch: apply %.16e rhs %.16e.', apply_error, rhs_error);
    end
    if numel(deltaU) ~= op.size(2) || any(~isfinite(J_scaled(:))) || any(~isfinite(deltaU(:)))
        error('test_BE2_scaled_jvp_operator_diagnostic:InvalidOutput', ...
            'scaled operator output has wrong size or nonfinite entries.');
    end

    diag = struct();
    diag.apply_relative_error = apply_error;
    diag.rhs_relative_error = rhs_error;
    diag.deltaU_norm = norm(deltaU(:), 2);
    diag.scaled_apply_norm = norm(J_scaled(:), 2);
    diag.q_scale = scales.q_scale;
    diag.v_scale = scales.v_scale;
end

function out = manual_res_scale(vec, scales, ops)
    [q, v] = BE2_unpack_unknown_qv(vec, ops);
    out = BE2_pack_unknown_qv(scales.res_q_scale .* q, scales.res_v_scale .* v);
end

function y = deterministic_direction(ops)
    q = zeros(ops.Ny, ops.Nx, 5);
    v = zeros(ops.Ny, ops.Nx, 3);
    q(:, :, 1) = 0.10 * sin(ops.X + 0.4);
    q(:, :, 2) = 0.05 * cos(ops.Y - 0.2);
    q(:, :, 3) = 0.03 * sin(ops.X + ops.Y);
    q(:, :, 4) = 0.02 * cos(ops.X - ops.Y);
    q(:, :, 5) = 0.01 * sin(2 * ops.X - ops.Y);
    v(:, :, 1) = 0.08 * cos(ops.X);
    v(:, :, 2) = 0.06 * sin(ops.Y);
    v(:, :, 3) = 0.04 * cos(ops.X - ops.Y);
    y = BE2_pack_unknown_qv(q, v);
    y = y ./ norm(y(:), 2);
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
