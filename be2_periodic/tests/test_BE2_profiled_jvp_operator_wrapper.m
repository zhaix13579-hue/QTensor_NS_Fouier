function diag = test_BE2_profiled_jvp_operator_wrapper()
%TEST_BE2_PROFILED_JVP_OPERATOR_WRAPPER Analytic JVP wrapper smoke.
    s = load(fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_coupled_directional_audit_case_v1.mat'), 'audit');
    audit = s.audit;
    ops = BE2_periodic_operators(audit.Nx, audit.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(audit.opts_relevant);
    prof = BE2_periodic_profile_context(struct('profile_runtime', true, ...
        'profile_fine_grained', true));
    opts.profile_runtime = true;
    opts.profile_fine_grained = true;
    opts.profile_id = prof.profile_id;
    opts.profile_context_initialized = true;

    base_op = BE2_make_jvp_operator_periodic(audit.U_base, audit.q_cur, ...
        audit.q_prev, audit.v_cur, audit.v_prev, audit.p_cur, ops, ...
        audit.params, BE2_default_options(audit.opts_relevant));
    wrapped_op = BE2_profiled_jvp_operator_wrapper(base_op, prof, opts);
    direct = BE2_apply_jvp_operator_periodic(base_op, audit.dU);
    profiled = BE2_apply_jvp_operator_periodic(wrapped_op, audit.dU);
    snap = BE2_periodic_profile_accumulator(prof, 'snapshot');
    err = norm(direct(:) - profiled(:), inf);
    if err ~= 0 || snap.jvp_apply_call_count < 1 || ...
            snap.gmres_call_count < 1
        error('test_BE2_profiled_jvp_operator_wrapper:Failed', ...
            'profiled JVP wrapper changed output or missed timing.');
    end

    diag = struct();
    diag.jvp_error_inf = err;
    diag.jvp_apply_call_count = snap.jvp_apply_call_count;
    diag.gmres_operator_call_count = snap.gmres_call_count;
end
