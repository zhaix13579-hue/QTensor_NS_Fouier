function diag = test_BE2_profile_jvp_component_terms_round47()
%TEST_BE2_PROFILE_JVP_COMPONENT_TERMS_ROUND47 Round 47 JVP timing smoke.
    s = load(fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_coupled_directional_audit_case_v1.mat'), 'audit');
    audit = s.audit;
    ops = BE2_periodic_operators(audit.Nx, audit.Ny, 2*pi, 2*pi);
    opts = BE2_enable_safe_performance_prototype(BE2_default_options( ...
        audit.opts_relevant), "constant_spectral_cache", ...
        "shape_only_buffers", "jvp_component_terms");
    op = BE2_make_jvp_operator_periodic(audit.U_base, audit.q_cur, ...
        audit.q_prev, audit.v_cur, audit.v_prev, audit.p_cur, ops, ...
        audit.params, audit.opts_relevant);
    direct = BE2_apply_jvp_operator_periodic(op, audit.dU);
    jdiag = BE2_profile_jvp_component_terms_round47(op, audit.dU, ...
        struct(), ops, audit.params, opts);
    legal = ["coarse", "partial", "component_level", "unresolved"];
    err = norm(direct(:) - jdiag.JdU(:), inf);
    if err ~= 0 || jdiag.total_time < 0 || ...
            ~any(jdiag.split_completeness == legal)
        error('test_BE2_profile_jvp_component_terms_round47:Failed', ...
            'JVP component timing changed output or bad split status.');
    end

    diag = struct();
    diag.jvp_error_inf = err;
    diag.total_time = jdiag.total_time;
    diag.constant_operator_access_time = jdiag.constant_operator_access_time;
    diag.split_completeness = jdiag.split_completeness;
end
