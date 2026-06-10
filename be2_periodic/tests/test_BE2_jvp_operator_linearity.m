function diag = test_BE2_jvp_operator_linearity()
%TEST_BE2_JVP_OPERATOR_LINEARITY Tests matrix-free analytic JVP linearity.
    [op, dU1, dU2] = local_operator_and_directions();
    a = 0.37;
    b = -1.21;

    lhs = BE2_apply_jvp_operator_periodic(op, a .* dU1 + b .* dU2);
    rhs = a .* BE2_apply_jvp_operator_periodic(op, dU1) ...
        + b .* BE2_apply_jvp_operator_periodic(op, dU2);
    err = relerr(lhs, rhs);
    assert_below(err, 2e-13, 'JVP operator linearity');
    if any(~isfinite(lhs(:))) || any(~isfinite(rhs(:)))
        error('test_BE2_jvp_operator_linearity:NonFinite', 'operator output contains NaN/Inf.');
    end

    diag = struct();
    diag.linearity_relative_error = err;
    diag.a = a;
    diag.b = b;
    diag.J_combined_norm = norm(lhs(:), 2);
    diag.J_linear_combo_norm = norm(rhs(:), 2);
end

function [op, dU1, dU2] = local_operator_and_directions()
    s = load(fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_coupled_directional_audit_case_v1.mat'), 'audit');
    audit = s.audit;
    ops = BE2_periodic_operators(audit.Nx, audit.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(audit.opts_relevant);
    op = BE2_make_jvp_operator_periodic( ...
        audit.U_base, audit.q_cur, audit.q_prev, audit.v_cur, audit.v_prev, ...
        audit.p_cur, ops, audit.params, opts);
    dU1 = audit.dU;
    [dq, dv] = BE2_unpack_unknown_qv(dU1, ops);
    dq2 = 0.5 .* circshift(dq, [1, 0, 0]);
    dv2 = -0.75 .* circshift(dv, [0, 1, 0]);
    dU2 = BE2_pack_unknown_qv(dq2, dv2);
    dU2 = dU2 ./ norm(dU2(:), 2);
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_jvp_operator_linearity:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
