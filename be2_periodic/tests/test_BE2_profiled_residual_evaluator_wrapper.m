function diag = test_BE2_profiled_residual_evaluator_wrapper()
%TEST_BE2_PROFILED_RESIDUAL_EVALUATOR_WRAPPER Residual wrapper smoke.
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
    resfun = @(U) BE2_residual_coupled_second_order_periodic(U, ...
        audit.q_cur, audit.q_prev, audit.v_cur, audit.v_prev, audit.p_cur, ...
        ops, audit.params, opts);
    wrapped = BE2_profiled_residual_evaluator_wrapper(resfun, prof, opts);
    [R0, terms0] = resfun(audit.U_base);
    [R1, terms1] = wrapped(audit.U_base);
    snap = BE2_periodic_profile_accumulator(prof, 'snapshot');
    err = norm(R0(:) - R1(:), inf);
    if err ~= 0 || terms0.R_norm ~= terms1.R_norm || ...
            snap.residual_eval_call_count < 1
        error('test_BE2_profiled_residual_evaluator_wrapper:Failed', ...
            'profiled residual wrapper changed output or missed timing.');
    end

    diag = struct();
    diag.residual_error_inf = err;
    diag.residual_eval_call_count = snap.residual_eval_call_count;
    diag.residual_eval_total_time = snap.residual_eval_total_time;
end
