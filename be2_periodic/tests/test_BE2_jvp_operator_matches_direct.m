function diag = test_BE2_jvp_operator_matches_direct()
%TEST_BE2_JVP_OPERATOR_MATCHES_DIRECT Compare op.apply with direct coupled JVP.
    s = load(fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_coupled_directional_audit_case_v1.mat'), 'audit');
    audit = s.audit;
    ops = BE2_periodic_operators(audit.Nx, audit.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(audit.opts_relevant);

    op = BE2_make_jvp_operator_periodic( ...
        audit.U_base, audit.q_cur, audit.q_prev, audit.v_cur, audit.v_prev, ...
        audit.p_cur, ops, audit.params, opts);
    via_op = BE2_apply_jvp_operator_periodic(op, audit.dU);
    direct = BE2_jvp_residual_coupled_second_order_periodic( ...
        audit.U_base, audit.dU, audit.q_cur, audit.q_prev, audit.v_cur, audit.v_prev, ...
        audit.p_cur, ops, audit.params, opts);
    R_direct = BE2_residual_coupled_second_order_periodic( ...
        audit.U_base, audit.q_cur, audit.q_prev, audit.v_cur, audit.v_prev, ...
        audit.p_cur, ops, audit.params, opts);

    jvp_error = relerr(via_op, direct);
    R_error = relerr(op.R_base, R_direct);
    assert_below(jvp_error, 0, 'operator/direct JVP');
    assert_below(R_error, 0, 'operator/direct R_base');

    diag = struct();
    diag.jvp_relative_error = jvp_error;
    diag.R_base_relative_error = R_error;
    diag.R_base_norm = op.R_base_norm;
    diag.operator_size = op.size;
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_jvp_operator_matches_direct:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
